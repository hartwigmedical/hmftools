package com.hartwig.hmftools.tars.liftback.merge;

import static com.hartwig.hmftools.common.bam.CigarUtils.indelAdjacentToTerminalSoftClip;
import static com.hartwig.hmftools.common.bam.CigarUtils.terminalMatchedRun;

import java.util.ArrayList;
import java.util.List;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeInterface;
import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.tars.liftback.EnsemblAnnotationIndex;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;

// Joins a primary placement to supplementaries that continue it across a splice junction, see README Step 2.2.
//   - a supplementary joins when it is on the same chromosome and strand and covers the primary's soft clip
//   - the junction goes at an annotated or motif splice site, then a mate's intron, then the middle of the overlap
public class SupplementaryMerger
{
    private final SpliceJunctions mSpliceJunctions;
    private final SupplementaryConfig mConfig;

    public SupplementaryMerger(
            final EnsemblAnnotationIndex annotationIndex, final RefGenomeInterface refGenome,
            final SupplementaryConfig config)
    {
        mSpliceJunctions = new SpliceJunctions(annotationIndex, refGenome);
        mConfig = config;
    }

    @Nullable
    public Orientation spliceStrand(final String chromosome, final int start, final String cigar)
    {
        return mSpliceJunctions.spliceStrand(chromosome, start, cigar);
    }

    public Result merge(final Placement placement)
    {
        List<CigarElement> primaryCigar = CigarUtils.cigarElementsFromStr(placement.primaryCigar());
        int primaryStart = placement.primaryStart();
        List<RecordAlignment> remaining = new ArrayList<>(placement.supplementaries());
        List<Integer> absorbed = new ArrayList<>();
        List<ChrBaseRegion> introns = new ArrayList<>();
        Orientation spliceStrand = null;
        boolean conflictingStrands = false;

        while(absorbed.size() < mConfig.MaxSuppMerges && !remaining.isEmpty()
                && (CigarUtils.leftSoftClipLength(primaryCigar) > 0 || CigarUtils.rightSoftClipLength(primaryCigar) > 0))
        {
            Merge merge = pickBestSupplementary(placement, primaryStart, primaryCigar, remaining);
            if(merge == null)
            {
                break;
            }

            primaryStart = merge.start();
            primaryCigar = merge.cigar();
            absorbed.add(merge.supplementary().recordIndex());
            introns.add(merge.intron());
            if(merge.spliceStrand() != null)
            {
                if(spliceStrand == null && !conflictingStrands)
                {
                    spliceStrand = merge.spliceStrand();
                }
                else if(spliceStrand != merge.spliceStrand())
                {
                    spliceStrand = null;
                    conflictingStrands = true;
                }
            }
            remaining.removeIf(supp -> supp.recordIndex() == merge.supplementary().recordIndex());
        }

        if(absorbed.isEmpty())
        {
            return Result.noMerge();
        }
        return new Result(CigarUtils.cigarElementsToStr(primaryCigar), primaryStart, absorbed, introns, spliceStrand);
    }

    @Nullable
    private Merge pickBestSupplementary(
            final Placement placement, final int primaryStart,
            final List<CigarElement> primaryCigar, final List<RecordAlignment> supps)
    {
        List<RecordAlignment> candidates = SupplementaryAlignmentSelector.select(
                placement.chromosome(), placement.forwardStrand(), primaryStart, primaryCigar,
                placement.readBasesHash(), supps);

        Merge best = null;
        boolean rightMerged = false;
        boolean leftMerged = false;
        for(RecordAlignment candidate : candidates)
        {
            Merge merge = tryMerge(placement, primaryStart, primaryCigar, candidate);
            if(merge == null)
            {
                continue;
            }

            if(merge.rightExtend() ? rightMerged : leftMerged)
            {
                return null;
            }

            rightMerged |= merge.rightExtend();
            leftMerged |= !merge.rightExtend();

            if(best == null || isBetterMerge(merge, best))
            {
                best = merge;
            }
        }
        return best;
    }

    @Nullable
    private Merge tryMerge(
            final Placement placement, final int primaryStart,
            final List<CigarElement> primaryCigar, final RecordAlignment supp)
    {
        LiftedAlignment alignment = supp.alignment();
        if(!placement.chromosome().equals(alignment.liftedPosition().Chromosome)
                || placement.forwardStrand() != alignment.forwardStrand())
        {
            return null;
        }

        List<CigarElement> suppCigar = CigarUtils.cigarElementsFromStr(alignment.liftedCigar());

        Side primarySide = Side.of(primaryStart, primaryCigar);
        int suppStart = alignment.liftedPosition().Position;
        ClampedSupp clamped = clampSuppToPrimaryBoundary(
                suppCigar, suppStart, primaryStart, primarySide.referenceEnd());
        if(clamped != null)
        {
            suppCigar = clamped.cigar();
            suppStart = clamped.start();
        }

        Side suppSide = Side.of(suppStart, suppCigar);
        boolean rightExtend = primarySide.trailingSoftClip() > 0 && suppSide.leadingSoftClip() > 0;
        boolean leftExtend = primarySide.leadingSoftClip() > 0 && suppSide.trailingSoftClip() > 0;

        if(!rightExtend && !leftExtend)
        {
            return null;
        }

        if(rightExtend && leftExtend)
        {
            if(suppSide.start() > primarySide.referenceEnd())
            {
                leftExtend = false;
            }
            else if(suppSide.referenceEnd() < primarySide.start())
            {
                rightExtend = false;
            }
            else
            {
                return null;
            }
        }

        boolean primaryIsUpstream = rightExtend;
        Side up = primaryIsUpstream ? primarySide : suppSide;
        Side down = primaryIsUpstream ? suppSide : primarySide;

        return mergeJunction(placement, up, down, primaryIsUpstream, supp);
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
                    return cutAt(suppCigar, suppStart, splitIndex, readAtSplit, true);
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

        return cutAt(suppCigar, refAfterSplit, splitIndex, readAtSplit, false);
    }

    private static ClampedSupp cutAt(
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

    @Nullable
    private Merge mergeJunction(
            final Placement placement, final Side up, final Side down,
            final boolean primaryIsUpstream, final RecordAlignment supp)
    {
        int upMatchedRead = placement.readLength() - up.trailingSoftClip();
        int overlap = upMatchedRead - down.leadingSoftClip();
        int intronLength = (down.start() - 1 - up.referenceEnd()) + overlap;

        if(!canJoin(up, down, overlap, intronLength))
        {
            return null;
        }

        // Annotation, motif, mate hint, then midpoint.
        Integer junctionReadPosition = scanJunctionPositions(placement, up, down, upMatchedRead, primaryIsUpstream);

        if(junctionReadPosition == null)
        {
            junctionReadPosition = junctionPositionFromMate(placement, up, down, upMatchedRead, primaryIsUpstream);
        }

        if(junctionReadPosition == null)
        {
            junctionReadPosition = (upMatchedRead + down.leadingSoftClip()) / 2;
            if(up.trailingMatch() <= upMatchedRead - junctionReadPosition
                    || down.leadingMatch() <= junctionReadPosition - down.leadingSoftClip())
            {
                return null;
            }
        }

        int upLoss = upMatchedRead - junctionReadPosition;
        int downLoss = junctionReadPosition - down.leadingSoftClip();
        List<CigarElement> merged = buildMergedCigar(up.cigar(), down.cigar(), upLoss, downLoss, intronLength);
        ChrBaseRegion intron = intronAt(placement, up, down, upMatchedRead, junctionReadPosition);
        return new Merge(up.start(), merged, intron, supp, primaryIsUpstream, mSpliceJunctions.strand(intron));
    }

    private boolean canJoin(final Side up, final Side down, final int overlap, final int intronLength)
    {
        return !indelAdjacentToTerminalSoftClip(up.cigar(), false)
                && !indelAdjacentToTerminalSoftClip(down.cigar(), true)
                && overlap >= 0
                && overlap <= mConfig.MaxSuppReadOverlap
                && down.start() > up.referenceEnd()
                && intronLength >= mConfig.MinIntronLength
                && intronLength <= mConfig.MaxIntronLength;
    }

    @Nullable
    private Integer scanJunctionPositions(
            final Placement placement, final Side up, final Side down,
            final int upMatchedRead, final boolean primaryIsUpstream)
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
            if(up.trailingMatch() <= upMatchedRead - readPosition
                    || down.leadingMatch() <= readPosition - down.leadingSoftClip())
                continue;

            SpliceJunctions.Tier tier = mSpliceJunctions.tier(intronAt(placement, up, down, upMatchedRead, readPosition));
            if(tier == SpliceJunctions.Tier.NONE)
                continue;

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

        if(bestPositions.isEmpty())
        {
            return null;
        }

        int index = bestPositions.size() == 1 ? 0 : Math.floorMod(tieBreakSeed(placement, up), bestPositions.size());
        return bestPositions.get(index);
    }

    private static ChrBaseRegion intronAt(
            final Placement placement, final Side up, final Side down,
            final int upMatchedRead, final int readPosition)
    {
        int upLoss = upMatchedRead - readPosition;
        int downLoss = readPosition - down.leadingSoftClip();
        return new ChrBaseRegion(
                placement.chromosome(), up.referenceEnd() - upLoss + 1, down.start() + downLoss - 1);
    }

    private static int tieBreakSeed(final Placement placement, final Side up)
    {
        return 31 * placement.readBasesHash() + up.referenceEnd();
    }

    @Nullable
    private Integer junctionPositionFromMate(
            final Placement placement, final Side up, final Side down,
            final int upMatchedRead, final boolean primaryIsUpstream)
    {
        for(ChrBaseRegion hint : placement.mateHintIntrons())
        {
            if(!hint.Chromosome.equals(placement.chromosome()))
                continue;

            int upLoss = primaryIsUpstream
                    ? up.referenceEnd() - hint.start() + 1
                    : upMatchedRead - (down.leadingSoftClip() + (hint.end() - (down.start() - 1)));

            int readPosition = upMatchedRead - upLoss;
            if(readPosition < down.leadingSoftClip() || readPosition > upMatchedRead)
                continue;
            if(up.trailingMatch() <= upLoss || down.leadingMatch() <= readPosition - down.leadingSoftClip())
                continue;

            return readPosition;
        }

        return null;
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

    private static boolean isBetterMerge(final Merge merge, final Merge best)
    {
        int mapQualityComparison = Integer.compare(merge.supplementary().mapQuality(), best.supplementary().mapQuality());
        if(mapQualityComparison != 0)
        {
            return mapQualityComparison > 0;
        }
        return merge.intron().baseLength() < best.intron().baseLength();
    }

    public record Placement(
            String chromosome, boolean forwardStrand, int readLength, int primaryStart, String primaryCigar,
            List<RecordAlignment> supplementaries, int readBasesHash, List<ChrBaseRegion> mateHintIntrons)
    {
    }

    public record Result(
            @Nullable String mergedCigar, int mergedStart, List<Integer> absorbedSupplementaryIndices,
            List<ChrBaseRegion> introducedIntrons, @Nullable Orientation spliceStrand)
    {
        static Result noMerge()
        {
            return new Result(null, -1, List.of(), List.of(), null);
        }

        public boolean merged()
        {
            return !absorbedSupplementaryIndices.isEmpty();
        }
    }

    private record ClampedSupp(int start, List<CigarElement> cigar)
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
                    terminalMatchedRun(cigar, false), terminalMatchedRun(cigar, true),
                    start + CigarUtils.cigarAlignedLength(cigar) - 1);
        }
    }

    private record Merge(
            int start, List<CigarElement> cigar, ChrBaseRegion intron, RecordAlignment supplementary,
            boolean rightExtend, @Nullable Orientation spliceStrand)
    {
    }
}
