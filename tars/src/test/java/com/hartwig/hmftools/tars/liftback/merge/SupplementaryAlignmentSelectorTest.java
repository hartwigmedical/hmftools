package com.hartwig.hmftools.tars.liftback.merge;

import static org.junit.Assert.assertEquals;

import java.util.ArrayList;
import java.util.List;

import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryMerger.Placement;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryMerger.SupplementaryAlignment;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryMerger.SupplementaryRecord;

import org.junit.Test;

public class SupplementaryAlignmentSelectorTest
{
    private static final String CHR1 = "chr1";
    private static final String CHR2 = "chr2";

    @Test
    public void testSupplementaryAlignmentSelectionOrder()
    {
        LiftedAlignment deletion = alignment(CHR1, true, 1800);
        LiftedAlignment duplication = alignment(CHR1, true, 900);
        LiftedAlignment inversion = alignment(CHR1, false, 1200);
        LiftedAlignment translocation = alignment(CHR2, true, 1010);

        assertEquals(
                List.of(deletion),
                pickedFor(record(0, 0, translocation, inversion, duplication, deletion)));
    }

    @Test
    public void testShortestSupplementaryAlignmentWithinType()
    {
        LiftedAlignment longDuplication = alignment(CHR1, true, 500);
        LiftedAlignment shortDuplication = alignment(CHR1, true, 900);
        LiftedAlignment longInversion = alignment(CHR1, false, 1800);
        LiftedAlignment shortInversion = alignment(CHR1, false, 1200);

        assertEquals(
                List.of(shortDuplication, shortInversion),
                pickedFor(record(0, 0, longDuplication, shortDuplication), record(1, 0, longInversion, shortInversion)));
    }

    @Test
    public void testPositiveMapQualityKeepsSupplementaryMainAlignment()
    {
        LiftedAlignment main = alignment(CHR2, true, 1010);
        LiftedAlignment deletion = alignment(CHR1, true, 1800);

        assertEquals(List.of(main), pickedFor(record(0, 20, main, deletion)));
    }

    @Test
    public void testSupplementaryPreferenceStopsPastOneMegabase()
    {
        LiftedAlignment distantDeletion = alignment(CHR1, true, 1_001_200);
        LiftedAlignment localInversion = alignment(CHR1, false, 1200);

        assertEquals(List.of(localInversion), pickedFor(record(0, 0, distantDeletion, localInversion)));
    }

    @Test
    public void testSupplementaryPreferenceIncludesOneMegabaseBoundary()
    {
        LiftedAlignment boundaryDeletion = alignment(CHR1, true, 1_001_094);
        LiftedAlignment localInversion = alignment(CHR1, false, 1200);

        assertEquals(List.of(boundaryDeletion), pickedFor(record(0, 0, localInversion, boundaryDeletion)));
    }

    @Test
    public void testMinusStrandSupplementaryDownstreamIsDeletion()
    {
        LiftedAlignment downstream = new LiftedAlignment(CHR1, 1200, "94S57M", 0, false, false, null);
        LiftedAlignment upstream = new LiftedAlignment(CHR1, 800, "94S57M", 0, false, false, null);

        List<SupplementaryAlignment> picked = SupplementaryAlignmentSelector.pickMainAlignments(
                new Placement(CHR1, false, 151, 1001, "94M57S", List.of(record(0, 0, upstream, downstream)), 0));

        assertEquals(downstream, picked.get(0).alignment());
    }

    // the alignment covers the primary's 57 clipped bases; on the reverse strand they sit at the CIGAR's right end
    private static LiftedAlignment alignment(final String chromosome, final boolean forwardStrand, final int position)
    {
        return new LiftedAlignment(chromosome, position, forwardStrand ? "94S57M" : "57M94S", 0, false, forwardStrand, null);
    }

    private static SupplementaryRecord record(final int recordIndex, final int mapQuality, final LiftedAlignment... alignments)
    {
        return new SupplementaryRecord(recordIndex, mapQuality, List.of(alignments));
    }

    private static List<LiftedAlignment> pickedFor(final SupplementaryRecord... records)
    {
        List<LiftedAlignment> picked = new ArrayList<>();
        for(SupplementaryAlignment supplementary : SupplementaryAlignmentSelector.pickMainAlignments(
                new Placement(CHR1, true, 151, 1001, "94M57S", List.of(records), 0)))
        {
            picked.add(supplementary.alignment());
        }
        return picked;
    }
}
