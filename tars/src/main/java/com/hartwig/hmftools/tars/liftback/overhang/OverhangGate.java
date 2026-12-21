package com.hartwig.hmftools.tars.liftback.overhang;

import static com.hartwig.hmftools.common.sv.StartEndIterator.SE_END;
import static com.hartwig.hmftools.common.sv.StartEndIterator.SE_START;
import static com.hartwig.hmftools.common.utils.Arrays.reverseArray;
import static com.hartwig.hmftools.tars.common.TarsConstants.MAX_SHORT_OVERHANG_LENGTH;
import static com.hartwig.hmftools.tars.common.TarsConstants.MIN_OVERHANG_SCORE;
import static com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer.bestScoringPrefixLength;
import static com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer.editDistance;
import static com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer.referenceBases;
import static com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer.ungappedScore;

import static htsjdk.samtools.util.SequenceUtil.basesEqual;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.codon.Nucleotides;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeInterface;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.tars.liftback.AlignmentKey;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.merge.SpliceJunctions;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.Cigar;
import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMRecord;

// Scores the short overhang at each end of a spliced alignment against the genome, see README Step 1.
//   - a weak overhang loses its junction: its bases are walked onto the genome from the inner exon, the rest soft clipped
public class OverhangGate
{
    private final RefGenomeInterface mRefGenome;
    private final SpliceJunctions mSpliceJunctions;

    public OverhangGate(final RefGenomeInterface refGenome, final SpliceJunctions spliceJunctions)
    {
        mRefGenome = refGenome;
        mSpliceJunctions = spliceJunctions;
    }

    public void collapseWeakOverhangs(final List<LiftedRecord> liftedRecords)
    {
        liftedRecords.replaceAll(this::collapseRecordOverhangs);
    }

    private LiftedRecord collapseRecordOverhangs(final LiftedRecord liftedRecord)
    {
        if(!liftedRecord.hasPlacement())
        {
            return liftedRecord;
        }

        // gate each alignment, the record's own first; a copy of a placement already kept is discarded, e.g. the genome hit
        // and a transcript hit lifting to the same place; an alternate the gate stripped of all its junctions is dropped
        Map<AlignmentKey, LiftedAlignment> gatedAlignments = new LinkedHashMap<>();
        for(LiftedAlignment alignment : liftedRecord.liftedAlignments())
        {
            LiftedAlignment gatedAlignment = collapseAlignmentOverhangs(alignment, liftedRecord.record());
            boolean isAlternate = !gatedAlignments.isEmpty();
            boolean lostAllJunctions = alignment.cigarHasN() && !gatedAlignment.cigarHasN();
            if(!(isAlternate && lostAllJunctions))
            {
                gatedAlignments.putIfAbsent(gatedAlignment.key(), gatedAlignment);
            }
        }

        return liftedRecord.withLiftedAlignments(new ArrayList<>(gatedAlignments.values()));
    }

    public LiftedAlignment collapseAlignmentOverhangs(final LiftedAlignment alignment, final SAMRecord record)
    {
        if(!alignment.cigarHasN())
        {
            return alignment;
        }

        byte[] readBases = alignment.forwardStrand() != record.getReadNegativeStrandFlag()
                ? record.getReadBases() : Nucleotides.reverseComplementBases(record.getReadBases());

        // an indel beside a junction: the junction moves to the best splice site the read fits there
        LiftedAlignment updatedAlignment = placeJunctionsBesideIndels(alignment, readBases);

        boolean multipleJunctions = updatedAlignment.alignedBlocks().size() > 2;
        for(int se = SE_START; se <= SE_END; ++se)
        {
            updatedAlignment = collapseOverhangPerEnd(updatedAlignment, readBases, se == SE_START, multipleJunctions);
        }

        return updatedAlignment;
    }

    private LiftedAlignment collapseOverhangPerEnd(
            final LiftedAlignment alignment, final byte[] readBases, final boolean leading, final boolean multipleJunctions)
    {
        // read inward from this end, the CIGAR must start [S] M N M, with the first M at most MAX_SHORT_OVERHANG_LENGTH long
        List<CigarElement> cigar = CigarUtils.cigarElementsFromStr(alignment.liftedCigar());
        if(!leading)
        {
            Collections.reverse(cigar);
        }

        int softclipLength = cigar.get(0).getOperator() == CigarOperator.S ? cigar.get(0).getLength() : 0;
        int overhangIndex = softclipLength > 0 ? 1 : 0;
        if(cigar.size() < overhangIndex + 3)
        {
            return alignment;
        }

        // TODO: short overhangs with indels are ignored
        CigarElement overhang = cigar.get(overhangIndex);
        CigarElement junction = cigar.get(overhangIndex + 1);
        CigarElement innerExon = cigar.get(overhangIndex + 2);
        if(overhang.getOperator() != CigarOperator.M || junction.getOperator() != CigarOperator.N
                || innerExon.getOperator() != CigarOperator.M || overhang.getLength() > MAX_SHORT_OVERHANG_LENGTH)
        {
            return alignment;
        }

        // 1c: one junction and no soft clip is kept as is
        if(!multipleJunctions && softclipLength == 0)
        {
            return alignment;
        }

        String chromosome = alignment.liftedPosition().Chromosome;
        List<BaseRegion> blocks = alignment.alignedBlocks();
        BaseRegion overhangRegion = leading ? blocks.get(0) : blocks.get(blocks.size() - 1);
        BaseRegion innerExonRegion = leading ? blocks.get(1) : blocks.get(blocks.size() - 2);
        int overhangLength = overhangRegion.baseLength();
        int overhangReadStart = leading ? softclipLength : readBases.length - softclipLength - overhangLength;
        byte[] overhangBases = Arrays.copyOfRange(readBases, overhangReadStart, overhangReadStart + overhangLength);
        byte[] overhangRef = referenceBases(mRefGenome, chromosome, overhangRegion.start(), overhangRegion.end());
        int overhangScore = ungappedScore(overhangBases, overhangRef);

        boolean keepJunction;
        if(multipleJunctions)
        {
            // 1b: several junctions
            keepJunction = overhangScore > 0;
            if(!keepJunction)
            {
                int intronicStart = leading ? innerExonRegion.start() - overhangLength : innerExonRegion.end() + 1;
                byte[] intronicRef = referenceBases(mRefGenome, chromosome, intronicStart, intronicStart + overhangLength - 1);
                keepJunction = ungappedScore(overhangBases, intronicRef) <= overhangScore;
            }
        }
        else
        {
            // 1a: one junction and a soft clip
            keepJunction = overhangScore > MIN_OVERHANG_SCORE;
        }

        if(keepJunction)
        {
            return alignment;
        }

        // read bases and reference run outward from the inner exon, overhang first
        int readThroughLength = softclipLength + overhangLength;
        byte[] readThroughBases;
        byte[] intronRef;
        if(leading)
        {
            int innerExonStart = innerExonRegion.start();
            readThroughBases = reverseArray(Arrays.copyOfRange(readBases, 0, readThroughLength));
            intronRef = reverseArray(referenceBases(mRefGenome, chromosome, innerExonStart - readThroughLength, innerExonStart - 1));
        }
        else
        {
            int innerExonEnd = innerExonRegion.end();
            readThroughBases = Arrays.copyOfRange(readBases, readBases.length - readThroughLength, readBases.length);
            intronRef = referenceBases(mRefGenome, chromosome, innerExonEnd + 1, innerExonEnd + readThroughLength);
        }

        int alignedIntoIntron = bestScoringPrefixLength(readThroughBases, intronRef);
        int newSoftclipLength = readThroughLength - alignedIntoIntron;

        List<CigarElement> collapsedCigar = new ArrayList<>();
        if(newSoftclipLength > 0)
        {
            collapsedCigar.add(new CigarElement(newSoftclipLength, CigarOperator.S));
        }
        collapsedCigar.add(new CigarElement(innerExon.getLength() + alignedIntoIntron, CigarOperator.M));
        collapsedCigar.addAll(cigar.subList(overhangIndex + 3, cigar.size()));
        if(!leading)
        {
            Collections.reverse(collapsedCigar);
        }

        int collapsedStart = leading ? innerExonRegion.start() - alignedIntoIntron : alignment.liftedPosition().Position;
        int numMismatches = editDistance(mRefGenome, chromosome, collapsedStart, new Cigar(collapsedCigar), readBases);
        return alignment.withLiftedCigar(collapsedStart, CigarUtils.cigarElementsToStr(collapsedCigar), numMismatches);
    }

    // e.g. 43M2D134N1D108M -> 45M137N106M when the junction fits an annotated splice site 2 bases later
    private LiftedAlignment placeJunctionsBesideIndels(final LiftedAlignment alignment, final byte[] readBases)
    {
        List<CigarElement> cigar = new ArrayList<>(CigarUtils.cigarElementsFromStr(alignment.liftedCigar()));
        List<CigarElement> placedCigar = new ArrayList<>();
        int readIndex = 0;
        int refPosition = alignment.liftedPosition().Position;
        for(int i = 0; i < cigar.size(); ++i)
        {
            CigarElement element = cigar.get(i);
            if(!element.getOperator().isIndelOrSkippedRegion())
            {
                placedCigar.add(element);
                readIndex += element.getOperator().consumesReadBases() ? element.getLength() : 0;
                refPosition += element.getOperator().consumesReferenceBases() ? element.getLength() : 0;
            }
            else
            {
                int runEnd = i;
                int runReadBases = 0;
                int runRefBases = 0;
                int runIntronBases = 0;
                while(runEnd < cigar.size() && cigar.get(runEnd).getOperator().isIndelOrSkippedRegion())
                {
                    CigarElement runElement = cigar.get(runEnd++);
                    runReadBases += runElement.getOperator() == CigarOperator.I ? runElement.getLength() : 0;
                    runRefBases += runElement.getOperator() != CigarOperator.I ? runElement.getLength() : 0;
                    runIntronBases += runElement.getOperator() == CigarOperator.N ? runElement.getLength() : 0;
                }

                CigarElement leftBlock = placedCigar.isEmpty() ? null : placedCigar.get(placedCigar.size() - 1);
                CigarElement rightBlock = runEnd < cigar.size() ? cigar.get(runEnd) : null;
                boolean betweenAlignedBlocks = leftBlock != null && leftBlock.getOperator().isAlignment()
                        && rightBlock != null && rightBlock.getOperator().isAlignment();
                boolean junctionBesideIndel = betweenAlignedBlocks && runIntronBases > 0 && runReadBases + runRefBases > runIntronBases
                        && runRefBases > runReadBases;
                Integer junctionReadIndex = junctionBesideIndel
                        ? bestJunctionReadIndex(
                        alignment, readBases, readIndex, refPosition, runReadBases, runRefBases,
                        leftBlock.getLength(), rightBlock.getLength())
                        : null;
                if(junctionReadIndex == null)
                {
                    placedCigar.addAll(cigar.subList(i, runEnd));
                    readIndex += runReadBases;
                    refPosition += runRefBases;
                }
                else
                {
                    int movedBases = junctionReadIndex - readIndex;
                    placedCigar.set(placedCigar.size() - 1, new CigarElement(leftBlock.getLength() + movedBases, CigarOperator.M));
                    placedCigar.add(new CigarElement(runRefBases - runReadBases, CigarOperator.N));
                    cigar.set(runEnd, new CigarElement(rightBlock.getLength() - movedBases + runReadBases, CigarOperator.M));
                    refPosition += movedBases + runRefBases - runReadBases;
                    readIndex = junctionReadIndex;
                }
                i = runEnd - 1;
            }
        }

        String placedCigarString = CigarUtils.cigarElementsToStr(placedCigar);
        if(placedCigarString.equals(alignment.liftedCigar()))
        {
            return alignment;
        }

        int alignmentStart = alignment.liftedPosition().Position;
        int numMismatches = editDistance(
                mRefGenome, alignment.liftedPosition().Chromosome, alignmentStart, new Cigar(placedCigar), readBases);
        return alignment.withLiftedCigar(alignmentStart, placedCigarString, numMismatches);
    }

    @Nullable
    private Integer bestJunctionReadIndex(
            final LiftedAlignment alignment, final byte[] readBases, final int runReadStart, final int runRefStart,
            final int runReadBases, final int runRefBases, final int leftMatchLength, final int rightMatchLength)
    {
        String chromosome = alignment.liftedPosition().Chromosome;
        int runReadEnd = runReadStart + runReadBases;
        int rightBlockStart = runRefStart + runRefBases;
        byte[] refAfterLeftBlock = referenceBases(mRefGenome, chromosome, runRefStart, runRefStart + runReadBases + rightMatchLength - 1);
        byte[] refBeforeRightBlock = referenceBases(
                mRefGenome, chromosome, rightBlockStart - runReadBases - leftMatchLength, rightBlockStart - 1);

        // slide the junction left while the read base before it matches the genome before the right block,
        // and right while the read base after it matches the genome after the left block; each block keeps at least one base
        int firstReadIndex = runReadStart - leftMatchLength + 1;
        int leftmostReadIndex = runReadEnd;
        while(leftmostReadIndex > firstReadIndex
                && basesEqual(readBases[leftmostReadIndex - 1], refBeforeRightBlock[leftmostReadIndex - firstReadIndex]))
        {
            --leftmostReadIndex;
        }

        int lastReadIndex = runReadEnd + rightMatchLength - 1;
        int rightmostReadIndex = runReadStart;
        while(rightmostReadIndex < lastReadIndex
                && basesEqual(readBases[rightmostReadIndex], refAfterLeftBlock[rightmostReadIndex - runReadStart]))
        {
            ++rightmostReadIndex;
        }

        // the best splice site on the transcript's strand wins, the leftmost on a tie
        int intronLength = runRefBases - runReadBases;
        SpliceJunctions.Tier bestTier = SpliceJunctions.Tier.NONE;
        Integer bestReadIndex = null;
        for(int junctionReadIndex = leftmostReadIndex; junctionReadIndex <= rightmostReadIndex; ++junctionReadIndex)
        {
            int intronStart = runRefStart + junctionReadIndex - runReadStart;
            ChrBaseRegion intron = new ChrBaseRegion(chromosome, intronStart, intronStart + intronLength - 1);
            SpliceJunctions.Tier tier = mSpliceJunctions.strand(intron) == alignment.transcriptStrand()
                    ? mSpliceJunctions.tier(intron) : SpliceJunctions.Tier.NONE;
            if(tier.compareTo(bestTier) > 0)
            {
                bestTier = tier;
                bestReadIndex = junctionReadIndex;
            }
        }
        return bestReadIndex;
    }
}
