package com.hartwig.hmftools.tars.liftback.merge;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.select.PairPriority;

import htsjdk.samtools.CigarElement;

// Picks one alignment per supplementary record from its own alignment and XA alternates, see README Step 2.1.
public final class SupplementaryAlignmentSelector
{
    public static List<RecordAlignment> select(
            final String primaryChromosome, final boolean primaryForwardStrand,
            final int primaryStart, final String primaryCigar, final int readBasesHash,
            final List<RecordAlignment> supplementaries)
    {
        return select(
                primaryChromosome, primaryForwardStrand, primaryStart,
                CigarUtils.cigarElementsFromStr(primaryCigar), readBasesHash, supplementaries);
    }

    public static List<RecordAlignment> select(
            final String primaryChromosome, final boolean primaryForwardStrand,
            final int primaryStart, final List<CigarElement> primaryCigar, final int readBasesHash,
            final List<RecordAlignment> supplementaries)
    {
        Map<Integer, RecordAlignment> selected = new LinkedHashMap<>();

        for(RecordAlignment candidate : supplementaries)
        {
            RecordAlignment current = selected.get(candidate.recordIndex());
            if(current == null)
            {
                selected.put(candidate.recordIndex(), candidate);
            }
            else if(current.mapQuality() == 0
                    && compare(primaryChromosome, primaryForwardStrand, primaryStart, primaryCigar, readBasesHash, candidate, current) < 0)
            {
                selected.put(candidate.recordIndex(), candidate);
            }
        }

        return new ArrayList<>(selected.values());
    }

    private static int compare(
            final String primaryChromosome, final boolean primaryForwardStrand,
            final int primaryStart, final List<CigarElement> primaryCigar, final int readBasesHash,
            final RecordAlignment candidate, final RecordAlignment current)
    {
        PairPriority candidatePriority = supplementaryPriority(
                primaryChromosome, primaryForwardStrand, primaryStart, primaryCigar, candidate);
        PairPriority currentPriority = supplementaryPriority(
                primaryChromosome, primaryForwardStrand, primaryStart, primaryCigar, current);

        int priorityComparison = candidatePriority.compareTo(currentPriority);
        if(priorityComparison != 0)
        {
            return priorityComparison;
        }

        int readHash = 31 * readBasesHash;
        return Integer.compareUnsigned(readHash + supplementaryHash(candidate), readHash + supplementaryHash(current));
    }

    private static PairPriority supplementaryPriority(
            final String primaryChromosome, final boolean primaryForwardStrand,
            final int primaryStart, final List<CigarElement> primaryCigar,
            final RecordAlignment supplementary)
    {
        LiftedAlignment alignment = supplementary.alignment();
        if(!primaryChromosome.equals(alignment.liftedPosition().Chromosome))
        {
            return PairPriority.OTHER;
        }

        List<CigarElement> supplementaryCigar = CigarUtils.cigarElementsFromStr(alignment.liftedCigar());
        int primaryLeadingClip = CigarUtils.leftSoftClipLength(primaryCigar);
        int supplementaryLeadingClip = CigarUtils.leftSoftClipLength(supplementaryCigar);
        if(primaryLeadingClip == supplementaryLeadingClip)
        {
            return PairPriority.OTHER;
        }

        boolean primaryLinksEnd = primaryLeadingClip < supplementaryLeadingClip;
        boolean supplementaryLinksEnd = !primaryLinksEnd;
        int primaryEnd = primaryStart + CigarUtils.cigarAlignedLength(primaryCigar) - 1;
        int supplementaryEnd = alignment.liftedPosition().Position + CigarUtils.cigarAlignedLength(supplementaryCigar) - 1;

        int primaryBreakend = breakendPosition(primaryStart, primaryEnd, primaryForwardStrand, primaryLinksEnd);
        int supplementaryBreakend = breakendPosition(
                alignment.liftedPosition().Position, supplementaryEnd, alignment.forwardStrand(), supplementaryLinksEnd);

        return PairPriority.of(
                primaryBreakend, breakendOrientation(primaryForwardStrand, primaryLinksEnd),
                supplementaryBreakend, breakendOrientation(alignment.forwardStrand(), supplementaryLinksEnd),
                Math.abs((long) primaryBreakend - supplementaryBreakend));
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

    private static int supplementaryHash(final RecordAlignment supplementary)
    {
        LiftedAlignment alignment = supplementary.alignment();
        return new SupplementaryKey(
                supplementary.recordIndex(), alignment.liftedPosition().Chromosome, alignment.forwardStrand(),
                alignment.liftedPosition().Position, alignment.liftedCigar(), supplementary.mapQuality()).hashCode();
    }

    private record SupplementaryKey(
            int index, String chromosome, boolean forwardStrand, int start, String cigar, int mapQuality)
    {
    }
}
