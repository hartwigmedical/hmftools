package com.hartwig.hmftools.tars.liftback.merge;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.PairPriority;
import com.hartwig.hmftools.tars.liftback.select.AlignmentSelector;

import htsjdk.samtools.CigarElement;

// Picks one alignment per supplementary record from its primary alignment and XA alternates, see README Step 2.1.
public class SupplementaryAlignmentSelector
{
    public static Map<Integer, AlignmentSelector.Selection> pickMainAlignments(
            final LiftedAlignment placement, final List<LiftedRecord> liftedRecords, final int readBasesHash)
    {
        List<CigarElement> placementCigar = CigarUtils.cigarElementsFromStr(placement.liftedCigar());
        Map<Integer, AlignmentSelector.Selection> picks = new HashMap<>();
        for(int recordIndex = 1; recordIndex < liftedRecords.size(); ++recordIndex)
        {
            LiftedRecord supplementary = liftedRecords.get(recordIndex);
            if(supplementary.hasPlacement())
            {
                picks.put(
                        recordIndex, pickMainAlignment(
                                placement, placementCigar, recordIndex, supplementary.mapQuality(),
                                supplementary.liftedAlignments(), readBasesHash));
            }
        }
        return picks;
    }

    private static AlignmentSelector.Selection pickMainAlignment(
            final LiftedAlignment placement, final List<CigarElement> placementCigar, final int recordIndex,
            final int mapQuality, final List<LiftedAlignment> alignments, final int readBasesHash)
    {
        if(mapQuality > 0)
        {
            return new AlignmentSelector.Selection(alignments.get(0), false);
        }

        List<LiftedAlignment> bestAlignments = new ArrayList<>();
        PairPriority bestPriority = PairPriority.OTHER;
        for(LiftedAlignment alignment : alignments)
        {
            PairPriority priority = supplementaryPriority(placement, placementCigar, alignment);
            int comparison = priority.compareTo(bestPriority);
            if(comparison < 0)
            {
                bestAlignments.clear();
                bestPriority = priority;
            }
            if(comparison <= 0)
            {
                bestAlignments.add(alignment);
            }
        }

        // a tie goes to the lowest hash of the read bases and the alignment
        int readHash = 31 * readBasesHash;
        LiftedAlignment picked = bestAlignments.get(0);
        for(LiftedAlignment alignment : bestAlignments)
        {
            if(Integer.compareUnsigned(
                    readHash + supplementaryHash(recordIndex, mapQuality, alignment),
                    readHash + supplementaryHash(recordIndex, mapQuality, picked)) < 0)
            {
                picked = alignment;
            }
        }
        return new AlignmentSelector.Selection(picked, bestAlignments.size() > 1);
    }

    private static PairPriority supplementaryPriority(
            final LiftedAlignment placement, final List<CigarElement> placementCigar, final LiftedAlignment supplementary)
    {
        List<CigarElement> supplementaryCigar = CigarUtils.cigarElementsFromStr(supplementary.liftedCigar());
        int placementReadStartClip = placement.forwardStrand()
                ? CigarUtils.leftSoftClipLength(placementCigar) : CigarUtils.rightSoftClipLength(placementCigar);
        int supplementaryReadStartClip = supplementary.forwardStrand()
                ? CigarUtils.leftSoftClipLength(supplementaryCigar) : CigarUtils.rightSoftClipLength(supplementaryCigar);
        if(placementReadStartClip == supplementaryReadStartClip)
        {
            return PairPriority.OTHER;
        }

        boolean placementCoversReadStart = placementReadStartClip < supplementaryReadStartClip;
        Orientation placementOrientation = placementCoversReadStart == placement.forwardStrand()
                ? Orientation.FORWARD : Orientation.REVERSE;
        Orientation supplementaryOrientation = placementCoversReadStart != supplementary.forwardStrand()
                ? Orientation.FORWARD : Orientation.REVERSE;
        int placementBreakend = placementOrientation.isForward() ? placement.alignedEnd() : placement.liftedPosition().Position;
        int supplementaryBreakend = supplementaryOrientation.isForward()
                ? supplementary.alignedEnd() : supplementary.liftedPosition().Position;

        return PairPriority.of(
                placement.liftedPosition().Chromosome, placementBreakend, placementOrientation,
                supplementary.liftedPosition().Chromosome, supplementaryBreakend, supplementaryOrientation,
                Math.abs((long) placementBreakend - supplementaryBreakend));
    }

    private static int supplementaryHash(final int recordIndex, final int mapQuality, final LiftedAlignment alignment)
    {
        return new SupplementaryKey(
                recordIndex, alignment.liftedPosition().Chromosome, alignment.forwardStrand(),
                alignment.liftedPosition().Position, alignment.liftedCigar(), mapQuality).hashCode();
    }

    private record SupplementaryKey(int index, String chromosome, boolean forwardStrand, int start, String cigar, int mapQuality)
    {
    }
}
