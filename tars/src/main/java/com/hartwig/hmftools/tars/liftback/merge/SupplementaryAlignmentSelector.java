package com.hartwig.hmftools.tars.liftback.merge;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryMerger.Placement;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryMerger.SupplementaryAlignment;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryMerger.SupplementaryRecord;
import com.hartwig.hmftools.tars.liftback.select.AlignmentSelector;
import com.hartwig.hmftools.tars.liftback.select.PairPriority;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.SAMRecord;

// Picks one alignment per supplementary record from its primary alignment and XA alternates, see README Step 2.1.
public final class SupplementaryAlignmentSelector
{
    static Map<Integer, AlignmentSelector.Selection> supplementaryPicks(final List<SupplementaryAlignment> mainAlignments)
    {
        Map<Integer, AlignmentSelector.Selection> picks = new HashMap<>();
        for(SupplementaryAlignment mainAlignment : mainAlignments)
        {
            picks.put(
                    mainAlignment.record().recordIndex(),
                    new AlignmentSelector.Selection(mainAlignment.alignment(), mainAlignment.randomTie()));
        }
        return picks;
    }

    static List<SupplementaryRecord> supplementaryRecords(final List<SAMRecord> records, final List<LiftedRecord> liftedRecords)
    {
        List<SupplementaryRecord> supplementaries = new ArrayList<>();
        for(int i = 1; i < records.size(); ++i)
        {
            LiftedRecord lifted = liftedRecords.get(i);
            if(lifted.hasPlacement())
            {
                supplementaries.add(new SupplementaryRecord(i, records.get(i).getMappingQuality(), lifted.liftedAlignments()));
            }
        }
        return List.copyOf(supplementaries);
    }

    public static List<SupplementaryAlignment> pickMainAlignments(final Placement placement)
    {
        List<CigarElement> primaryCigar = CigarUtils.cigarElementsFromStr(placement.primaryCigar());
        int readHash = 31 * placement.readBasesHash();
        List<SupplementaryAlignment> picked = new ArrayList<>(placement.supplementaries().size());
        for(SupplementaryRecord supplementary : placement.supplementaries())
        {
            SupplementaryAlignment best = null;
            boolean randomTie = false;
            for(int alignmentIndex = 0; alignmentIndex < supplementary.alignments().size(); ++alignmentIndex)
            {
                SupplementaryAlignment candidate = new SupplementaryAlignment(supplementary, alignmentIndex, false);
                if(best == null)
                {
                    best = candidate;
                    continue;
                }
                if(supplementary.mapQuality() > 0)
                {
                    continue;
                }

                int comparison = supplementaryPriority(placement, primaryCigar, candidate)
                        .compareTo(supplementaryPriority(placement, primaryCigar, best));
                if(comparison == 0)
                {
                    randomTie = true;
                    comparison = Integer.compareUnsigned(readHash + supplementaryHash(candidate), readHash + supplementaryHash(best));
                }
                else if(comparison < 0)
                {
                    randomTie = false;
                }

                if(comparison < 0)
                {
                    best = candidate;
                }
            }
            picked.add(new SupplementaryAlignment(supplementary, best.alignmentIndex(), randomTie));
        }
        return picked;
    }

    private static PairPriority supplementaryPriority(
            final Placement placement, final List<CigarElement> primaryCigar, final SupplementaryAlignment supplementary)
    {
        LiftedAlignment alignment = supplementary.alignment();
        if(!placement.chromosome().equals(alignment.liftedPosition().Chromosome))
        {
            return PairPriority.OTHER;
        }

        List<CigarElement> supplementaryCigar = CigarUtils.cigarElementsFromStr(alignment.liftedCigar());
        int primaryReadStartClip = clipAtReadStart(primaryCigar, placement.forwardStrand());
        int supplementaryReadStartClip = clipAtReadStart(supplementaryCigar, alignment.forwardStrand());
        if(primaryReadStartClip == supplementaryReadStartClip)
        {
            return PairPriority.OTHER;
        }

        boolean primaryLinksEnd = primaryReadStartClip < supplementaryReadStartClip;
        boolean supplementaryLinksEnd = !primaryLinksEnd;
        int primaryEnd = placement.primaryStart() + CigarUtils.cigarAlignedLength(primaryCigar) - 1;
        int supplementaryEnd = alignment.liftedPosition().Position + CigarUtils.cigarAlignedLength(supplementaryCigar) - 1;

        int primaryBreakend = breakendPosition(placement.primaryStart(), primaryEnd, placement.forwardStrand(), primaryLinksEnd);
        int supplementaryBreakend = breakendPosition(
                alignment.liftedPosition().Position, supplementaryEnd, alignment.forwardStrand(), supplementaryLinksEnd);

        return PairPriority.of(
                primaryBreakend, breakendOrientation(placement.forwardStrand(), primaryLinksEnd),
                supplementaryBreakend, breakendOrientation(alignment.forwardStrand(), supplementaryLinksEnd),
                Math.abs((long) primaryBreakend - supplementaryBreakend));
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

    private static int supplementaryHash(final SupplementaryAlignment supplementary)
    {
        LiftedAlignment alignment = supplementary.alignment();
        return new SupplementaryKey(
                supplementary.record().recordIndex(), alignment.liftedPosition().Chromosome, alignment.forwardStrand(),
                alignment.liftedPosition().Position, alignment.liftedCigar(), supplementary.record().mapQuality()).hashCode();
    }

    private record SupplementaryKey(
            int index, String chromosome, boolean forwardStrand, int start, String cigar, int mapQuality)
    {
    }
}
