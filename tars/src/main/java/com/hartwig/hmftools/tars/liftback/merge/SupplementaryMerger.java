package com.hartwig.hmftools.tars.liftback.merge;

import static com.hartwig.hmftools.common.bam.CigarUtils.indelAdjacentToSoftClip;
import static com.hartwig.hmftools.common.bam.CigarUtils.matchLengthAdjacentToSoftClip;
import static com.hartwig.hmftools.tars.common.TarsConstants.SUPP_MERGE_MAX_OVERLAP_BASES;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeInterface;
import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.tars.liftback.EnsemblAnnotationIndex;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.select.AlignmentSelector;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;

// Joins a primary placement to supplementaries that continue it across a splice junction, see README Step 2.
//   - each supplementary record's main alignment is picked once, then each terminal soft clip takes at most one merge
//   - a supplementary joins when it is on the same chromosome and strand and covers the primary's soft clip
//   - the junction goes at an annotated or motif splice site, then the middle of the overlap
public class SupplementaryMerger
{
    private final SpliceJunctions mSpliceJunctions;
    private final int mMinIntronLength;
    private final int mMaxIntronLength;

    public SupplementaryMerger(
            final EnsemblAnnotationIndex annotationIndex, final RefGenomeInterface refGenome,
            final int minIntronLength, final int maxIntronLength)
    {
        mSpliceJunctions = new SpliceJunctions(annotationIndex, refGenome);
        mMinIntronLength = minIntronLength;
        mMaxIntronLength = maxIntronLength;
    }

    public SpliceJunctions spliceJunctions() { return mSpliceJunctions; }

    @Nullable
    public LiftedAlignment mergeAtSoftClip(
            final LiftedAlignment placement, final LiftedAlignment merged, final List<LiftedRecord> liftedRecords,
            final int readLength, final int readBasesHash, final boolean leading)
    {
        Side primarySide = Side.of(merged.liftedPosition().Position, CigarUtils.cigarElementsFromStr(merged.liftedCigar()));

        // 2.2a: the one pick that continues this soft clip
        Join join = null;
        for(Map.Entry<Integer, AlignmentSelector.Selection> pick : placement.supplementaryPicks().entrySet())
        {
            Join pickJoin = formJoin(placement, primarySide, pick.getKey(), pick.getValue().alignment(), readLength, leading);
            if(pickJoin != null)
            {
                // two picks continue the same soft clip; ambiguous, neither merges
                if(join != null)
                {
                    return null;
                }
                join = pickJoin;
            }
        }

        return join != null ? mergeAtJunction(placement, merged, liftedRecords, join, readBasesHash, leading) : null;
    }

    @Nullable
    private Join formJoin(
            final LiftedAlignment placement, final Side primarySide, final int recordIndex, final LiftedAlignment supp,
            final int readLength, final boolean leading)
    {
        if(!placement.liftedPosition().Chromosome.equals(supp.liftedPosition().Chromosome)
                || placement.forwardStrand() != supp.forwardStrand())
        {
            return null;
        }

        // a spliced supplementary that overlaps the primary is cut at its intron; only the part outside the primary joins
        List<CigarElement> suppCigar = CigarUtils.cigarElementsFromStr(supp.liftedCigar());
        int suppStart = supp.liftedPosition().Position;
        ClampedSupp clamped = clampSuppToPrimaryBoundary(suppCigar, suppStart, primarySide.start(), primarySide.referenceEnd());
        if(clamped != null)
        {
            suppCigar = clamped.cigar();
            suppStart = clamped.start();
        }

        Side suppSide = Side.of(suppStart, suppCigar);
        Side up = leading ? suppSide : primarySide;
        Side down = leading ? primarySide : suppSide;
        if(up.trailingSoftClip() == 0 || down.leadingSoftClip() == 0)
        {
            return null;
        }

        int upMatchedRead = readLength - up.trailingSoftClip();
        int overlap = upMatchedRead - down.leadingSoftClip();
        int intronLength = (down.start() - 1 - up.referenceEnd()) + overlap;
        if(!canJoin(up, down, overlap, intronLength))
        {
            return null;
        }

        return new Join(recordIndex, up, down, upMatchedRead, intronLength);
    }

    @Nullable
    private LiftedAlignment mergeAtJunction(
            final LiftedAlignment placement, final LiftedAlignment merged, final List<LiftedRecord> liftedRecords,
            final Join join, final int readBasesHash, final boolean leading)
    {
        String chromosome = placement.liftedPosition().Chromosome;
        Side up = join.up();
        Side down = join.down();
        int upMatchedRead = join.upMatchedRead();

        // 2.2b: junction inside the overlap: annotated, motif, then midpoint
        Integer junctionReadPosition = findAnnotatedOrMotifJunction(chromosome, up, down, upMatchedRead, !leading, readBasesHash);
        if(junctionReadPosition == null)
        {
            junctionReadPosition = (upMatchedRead + down.leadingSoftClip()) / 2;

            // the midpoint empties an anchor block; no merge
            if(up.trailingMatch() <= upMatchedRead - junctionReadPosition
                    || down.leadingMatch() <= junctionReadPosition - down.leadingSoftClip())
            {
                return null;
            }
        }

        int upLoss = upMatchedRead - junctionReadPosition;
        int downLoss = junctionReadPosition - down.leadingSoftClip();
        List<CigarElement> mergedCigar = buildMergedCigar(up.cigar(), down.cigar(), upLoss, downLoss, join.intronLength());

        List<Integer> absorbed = new ArrayList<>(merged.mergedSupplementaryIndices());
        absorbed.add(join.recordIndex());
        List<ChrBaseRegion> introns = new ArrayList<>(merged.mergedSupplementaryIntrons());
        introns.add(intronAt(chromosome, up, down, upMatchedRead, junctionReadPosition));
        int mapQuality = Math.max(merged.mergedSupplementaryMapQuality(), liftedRecords.get(join.recordIndex()).mapQuality());

        return placement.withSupplementaryMerge(
                up.start(), CigarUtils.cigarElementsToStr(mergedCigar), absorbed, introns, mapQuality, mergedSpliceStrand(introns));
    }

    @Nullable
    private static ClampedSupp clampSuppToPrimaryBoundary(
            final List<CigarElement> suppCigar, final int suppStart,
            final int primaryStart, final int primaryRefEnd)
    {
        boolean keepHead = suppStart < primaryStart;
        if(!keepHead && suppStart + CigarUtils.cigarAlignedLength(suppCigar) - 1 <= primaryRefEnd)
        {
            return null;
        }

        int refCursor = suppStart;
        int readCursor = 0;
        int splitIndex = -1;
        int readAtSplit = 0;
        int refAfterSplit = -1;
        boolean lastBlockInsidePrimary = false;

        for(int i = 0; i < suppCigar.size(); ++i)
        {
            CigarOperator op = suppCigar.get(i).getOperator();
            int length = suppCigar.get(i).getLength();

            if(keepHead)
            {
                if(op == CigarOperator.N && splitIndex == -1)
                {
                    splitIndex = i;
                    readAtSplit = readCursor;
                }
                else if(splitIndex != -1 && refCursor >= primaryStart && op.isAlignment())
                {
                    return cutAtIntron(suppCigar, suppStart, splitIndex, readAtSplit, true);
                }
            }
            else
            {
                if(op.isAlignment())
                {
                    lastBlockInsidePrimary = refCursor + length - 1 <= primaryRefEnd;
                }
                else if(op == CigarOperator.N && lastBlockInsidePrimary)
                {
                    splitIndex = i;
                    readAtSplit = readCursor;
                    refAfterSplit = refCursor + length;
                }
            }

            if(op.consumesReferenceBases())
            {
                refCursor += length;
            }
            if(op.consumesReadBases())
            {
                readCursor += length;
            }
        }

        if(keepHead || splitIndex == -1)
        {
            return null;
        }

        return cutAtIntron(suppCigar, refAfterSplit, splitIndex, readAtSplit, false);
    }

    private static ClampedSupp cutAtIntron(
            final List<CigarElement> suppCigar, final int start,
            final int splitIndex, final int readAtSplit, final boolean keepHead)
    {
        List<CigarElement> trimmed = new ArrayList<>(suppCigar.size());

        if(keepHead)
        {
            trimmed.addAll(suppCigar.subList(0, splitIndex));
            int clipLength = CigarUtils.cigarBaseLength(suppCigar) - readAtSplit;
            trimmed.add(new CigarElement(clipLength, CigarOperator.S));
        }
        else
        {
            trimmed.add(new CigarElement(readAtSplit, CigarOperator.S));
            trimmed.addAll(suppCigar.subList(splitIndex + 1, suppCigar.size()));
        }

        return new ClampedSupp(start, trimmed);
    }

    private boolean canJoin(final Side up, final Side down, final int overlap, final int intronLength)
    {
        return !indelAdjacentToSoftClip(up.cigar(), false)
                && !indelAdjacentToSoftClip(down.cigar(), true)
                && overlap >= 0
                && overlap <= SUPP_MERGE_MAX_OVERLAP_BASES
                && down.start() > up.referenceEnd()
                && intronLength >= mMinIntronLength
                && intronLength <= mMaxIntronLength;
    }

    @Nullable
    private Integer findAnnotatedOrMotifJunction(
            final String chromosome, final Side up, final Side down,
            final int upMatchedRead, final boolean primaryIsUpstream, final int readBasesHash)
    {
        SpliceJunctions.Tier bestTier = SpliceJunctions.Tier.NONE;
        List<Integer> bestPositions = new ArrayList<>();

        int firstPosition = primaryIsUpstream ? upMatchedRead : down.leadingSoftClip();
        int lastPosition = primaryIsUpstream ? down.leadingSoftClip() : upMatchedRead;
        int step = primaryIsUpstream ? -1 : 1;
        for(int readPosition = firstPosition;
                primaryIsUpstream ? readPosition >= lastPosition : readPosition <= lastPosition;
                readPosition += step)
        {
            SpliceJunctions.Tier tier = SpliceJunctions.Tier.NONE;
            if(up.trailingMatch() > upMatchedRead - readPosition && down.leadingMatch() > readPosition - down.leadingSoftClip())
            {
                tier = mSpliceJunctions.tier(intronAt(chromosome, up, down, upMatchedRead, readPosition));
            }

            if(tier != SpliceJunctions.Tier.NONE)
            {
                int tierComparison = tier.compareTo(bestTier);
                if(tierComparison > 0)
                {
                    bestTier = tier;
                    bestPositions.clear();
                }
                if(tierComparison >= 0)
                {
                    bestPositions.add(readPosition);
                }
            }
        }

        if(bestPositions.isEmpty())
        {
            return null;
        }

        int index = bestPositions.size() == 1 ? 0 : Math.floorMod(31 * readBasesHash + up.referenceEnd(), bestPositions.size());
        return bestPositions.get(index);
    }

    private static ChrBaseRegion intronAt(
            final String chromosome, final Side up, final Side down,
            final int upMatchedRead, final int readPosition)
    {
        int upLoss = upMatchedRead - readPosition;
        int downLoss = readPosition - down.leadingSoftClip();
        return new ChrBaseRegion(chromosome, up.referenceEnd() - upLoss + 1, down.start() + downLoss - 1);
    }

    private static List<CigarElement> buildMergedCigar(
            final List<CigarElement> upCigar, final List<CigarElement> downCigar,
            final int upLoss, final int downLoss, final int intronLength)
    {
        List<CigarElement> merged = new ArrayList<>(upCigar.size() + downCigar.size());
        for(int i = 0; i < upCigar.size() - 1; ++i)
        {
            if(i == upCigar.size() - 2 && upLoss > 0)
            {
                merged.add(new CigarElement(upCigar.get(i).getLength() - upLoss, upCigar.get(i).getOperator()));
            }
            else
            {
                merged.add(upCigar.get(i));
            }
        }
        merged.add(new CigarElement(intronLength, CigarOperator.N));
        for(int i = 1; i < downCigar.size(); ++i)
        {
            if(i == 1 && downLoss > 0)
            {
                merged.add(new CigarElement(downCigar.get(i).getLength() - downLoss, downCigar.get(i).getOperator()));
            }
            else
            {
                merged.add(downCigar.get(i));
            }
        }
        return merged;
    }

    @Nullable
    private Orientation mergedSpliceStrand(final List<ChrBaseRegion> introns)
    {
        Orientation mergedStrand = null;
        for(ChrBaseRegion intron : introns)
        {
            Orientation strand = mSpliceJunctions.strand(intron);
            if(strand != null)
            {
                if(mergedStrand != null && mergedStrand != strand)
                {
                    return null;
                }
                mergedStrand = strand;
            }
        }
        return mergedStrand;
    }

    private record ClampedSupp(int start, List<CigarElement> cigar)
    {
    }

    private record Join(
            int recordIndex,
            Side up,
            Side down,
            int upMatchedRead,
            int intronLength
    )
    {
    }

    private record Side(
            int start, List<CigarElement> cigar,
            int leadingSoftClip, int trailingSoftClip,
            int leadingMatch, int trailingMatch, int referenceEnd)
    {
        static Side of(final int start, final List<CigarElement> cigar)
        {
            return new Side(
                    start, cigar,
                    CigarUtils.leftSoftClipLength(cigar), CigarUtils.rightSoftClipLength(cigar),
                    matchLengthAdjacentToSoftClip(cigar, true), matchLengthAdjacentToSoftClip(cigar, false),
                    start + CigarUtils.cigarAlignedLength(cigar) - 1);
        }
    }
}
