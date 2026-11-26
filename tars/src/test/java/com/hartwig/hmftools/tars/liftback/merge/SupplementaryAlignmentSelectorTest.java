package com.hartwig.hmftools.tars.liftback.merge;

import static org.junit.Assert.assertEquals;

import java.util.List;

import com.hartwig.hmftools.tars.liftback.LiftedAlignment;

import org.junit.Test;

public class SupplementaryAlignmentSelectorTest
{
    private static final String CHR1 = "chr1";
    private static final String CHR2 = "chr2";

    @Test
    public void testSupplementaryAlignmentSelectionOrder()
    {
        RecordAlignment deletion = supp(0, CHR1, true, 1800, 0);
        RecordAlignment duplication = supp(0, CHR1, true, 900, 0);
        RecordAlignment inversion = supp(0, CHR1, false, 1200, 0);
        RecordAlignment translocation = supp(0, CHR2, true, 1010, 0);

        assertEquals(
                List.of(deletion),
                selectSupplementaries(translocation, inversion, duplication, deletion));
    }

    @Test
    public void testShortestSupplementaryAlignmentWithinType()
    {
        RecordAlignment longDuplication = supp(0, CHR1, true, 500, 0);
        RecordAlignment shortDuplication = supp(0, CHR1, true, 900, 0);
        RecordAlignment longInversion = supp(1, CHR1, false, 1800, 0);
        RecordAlignment shortInversion = supp(1, CHR1, false, 1200, 0);

        assertEquals(
                List.of(shortDuplication, shortInversion),
                selectSupplementaries(longDuplication, shortDuplication, longInversion, shortInversion));
    }

    @Test
    public void testPositiveMapQualityKeepsSupplementaryMainAlignment()
    {
        RecordAlignment main = supp(0, CHR2, true, 1010, 20);
        RecordAlignment deletion = supp(0, CHR1, true, 1800, 20);

        assertEquals(List.of(main), selectSupplementaries(main, deletion));
    }

    @Test
    public void testSupplementaryPreferenceStopsPastOneMegabase()
    {
        RecordAlignment distantDeletion = supp(0, CHR1, true, 1_001_200, 0);
        RecordAlignment localInversion = supp(0, CHR1, false, 1200, 0);

        assertEquals(List.of(localInversion), selectSupplementaries(distantDeletion, localInversion));
    }

    @Test
    public void testSupplementaryPreferenceIncludesOneMegabaseBoundary()
    {
        RecordAlignment boundaryDeletion = supp(0, CHR1, true, 1_001_094, 0);
        RecordAlignment localInversion = supp(0, CHR1, false, 1200, 0);

        assertEquals(List.of(boundaryDeletion), selectSupplementaries(localInversion, boundaryDeletion));
    }

    private static RecordAlignment supp(
            final int recordIndex, final String chromosome, final boolean forwardStrand,
            final int position, final int mapQuality)
    {
        LiftedAlignment alignment = new LiftedAlignment(
                chromosome, position, "94S57M", 0, false, forwardStrand, null);
        return new RecordAlignment(recordIndex, 0, alignment, mapQuality);
    }

    private static List<RecordAlignment> selectSupplementaries(
            final RecordAlignment... alignments)
    {
        return SupplementaryAlignmentSelector.select(
                CHR1, true, 1001, "94M57S", 0, List.of(alignments));
    }
}
