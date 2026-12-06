package com.hartwig.hmftools.tars.liftback.merge;

import java.util.HashMap;
import java.util.List;
import java.util.Map;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.select.AlignmentSelector;
import com.hartwig.hmftools.tars.liftback.select.PairPriority;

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
                picks.put(recordIndex, pickMainAlignment(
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

        int readHash = 31 * readBasesHash;
        int bestIndex = 0;
        boolean randomTie = false;
        for(int alignmentIndex = 1; alignmentIndex < alignments.size(); ++alignmentIndex)
        {
            LiftedAlignment candidate = alignments.get(alignmentIndex);
            LiftedAlignment best = alignments.get(bestIndex);
            int comparison = supplementaryPriority(placement, placementCigar, candidate)
                    .compareTo(supplementaryPriority(placement, placementCigar, best));
            if(comparison == 0)
            {
                randomTie = true;
                comparison = Integer.compareUnsigned(
                        readHash + supplementaryHash(recordIndex, mapQuality, candidate),
                        readHash + supplementaryHash(recordIndex, mapQuality, best));
            }
            else if(comparison < 0)
            {
                randomTie = false;
            }

            if(comparison < 0)
            {
                bestIndex = alignmentIndex;
            }
        }
        return new AlignmentSelector.Selection(alignments.get(bestIndex), randomTie);
    }

    private static PairPriority supplementaryPriority(
            final LiftedAlignment placement, final List<CigarElement> placementCigar, final LiftedAlignment supplementary)
    {
        if(!placement.liftedPosition().Chromosome.equals(supplementary.liftedPosition().Chromosome))
        {
            return PairPriority.OTHER;
        }

        List<CigarElement> supplementaryCigar = CigarUtils.cigarElementsFromStr(supplementary.liftedCigar());
        int placementReadStartClip = clipAtReadStart(placementCigar, placement.forwardStrand());
        int supplementaryReadStartClip = clipAtReadStart(supplementaryCigar, supplementary.forwardStrand());
        if(placementReadStartClip == supplementaryReadStartClip)
        {
            return PairPriority.OTHER;
        }

        boolean placementLinksEnd = placementReadStartClip < supplementaryReadStartClip;
        boolean supplementaryLinksEnd = !placementLinksEnd;
        int placementStart = placement.liftedPosition().Position;
        int placementEnd = placementStart + CigarUtils.cigarAlignedLength(placementCigar) - 1;
        int supplementaryStart = supplementary.liftedPosition().Position;
        int supplementaryEnd = supplementaryStart + CigarUtils.cigarAlignedLength(supplementaryCigar) - 1;

        int placementBreakend = breakendPosition(placementStart, placementEnd, placement.forwardStrand(), placementLinksEnd);
        int supplementaryBreakend = breakendPosition(
                supplementaryStart, supplementaryEnd, supplementary.forwardStrand(), supplementaryLinksEnd);

        return PairPriority.of(
                placementBreakend, breakendOrientation(placement.forwardStrand(), placementLinksEnd),
                supplementaryBreakend, breakendOrientation(supplementary.forwardStrand(), supplementaryLinksEnd),
                Math.abs((long) placementBreakend - supplementaryBreakend));
    }

    private static int clipAtReadStart(final List<CigarElement> cigar, final boolean forwardStrand)
    {
        return forwardStrand ? CigarUtils.leftSoftClipLength(cigar) : CigarUtils.rightSoftClipLength(cigar);
    }

    private static int breakendPosition(final int start, final int end, final boolean forwardStrand, final boolean linksEnd)
    {
        if(linksEnd)
        {
            return forwardStrand ? end : start;
        }
        return forwardStrand ? start : end;
    }

    private static Orientation breakendOrientation(final boolean forwardStrand, final boolean linksEnd)
    {
        return linksEnd == forwardStrand ? Orientation.FORWARD : Orientation.REVERSE;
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
