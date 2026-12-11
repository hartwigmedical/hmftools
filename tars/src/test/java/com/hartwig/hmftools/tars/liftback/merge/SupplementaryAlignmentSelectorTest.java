package com.hartwig.hmftools.tars.liftback.merge;

import static com.hartwig.hmftools.common.bam.CigarUtils.cigarFromStr;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_2;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.createSamRecordUnpaired;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.select.AlignmentSelector.Selection;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

public class SupplementaryAlignmentSelectorTest
{
    @Test
    public void testPositiveMapQualityKeepsSupplementaryMainAlignment()
    {
        LiftedAlignment main = alignment(CHR_2, true, 1010);
        LiftedAlignment deletion = alignment(CHR_1, true, 1800);

        assertEquals(main, pick(true, supplementary(20, main, deletion)).get(1).alignment());
    }

    @Test
    public void testMapQualityZeroPicksClosestByStructuralVariantType()
    {
        LiftedAlignment deletion = alignment(CHR_1, true, 1800);
        LiftedAlignment duplication = alignment(CHR_1, true, 900);
        LiftedAlignment inversion = alignment(CHR_1, false, 1200);
        LiftedAlignment translocation = alignment(CHR_2, true, 1010);
        assertEquals(deletion, pick(true, supplementary(0, translocation, inversion, duplication, deletion)).get(1).alignment());

        LiftedAlignment longDuplication = alignment(CHR_1, true, 500);
        LiftedAlignment shortDuplication = alignment(CHR_1, true, 900);
        LiftedAlignment longInversion = alignment(CHR_1, false, 1800);
        LiftedAlignment shortInversion = alignment(CHR_1, false, 1200);
        Map<Integer, Selection> shortestPicks = pick(
                true, supplementary(0, longDuplication, shortDuplication), supplementary(0, longInversion, shortInversion));
        assertEquals(shortDuplication, shortestPicks.get(1).alignment());
        assertEquals(shortInversion, shortestPicks.get(2).alignment());
    }

    @Test
    public void testSupplementaryPreferenceLimitedToOneMegabase()
    {
        LiftedAlignment localInversion = alignment(CHR_1, false, 1200);

        LiftedAlignment distantDeletion = alignment(CHR_1, true, 1_001_200);
        assertEquals(localInversion, pick(true, supplementary(0, distantDeletion, localInversion)).get(1).alignment());

        LiftedAlignment boundaryDeletion = alignment(CHR_1, true, 1_001_094);
        assertEquals(boundaryDeletion, pick(true, supplementary(0, localInversion, boundaryDeletion)).get(1).alignment());
    }

    @Test
    public void testMinusStrandSupplementaryDownstreamIsDeletion()
    {
        LiftedAlignment downstream = new LiftedAlignment(CHR_1, 1200, "94S57M", 0, false, false, null);
        LiftedAlignment upstream = new LiftedAlignment(CHR_1, 800, "94S57M", 0, false, false, null);

        assertEquals(downstream, pick(false, supplementary(0, upstream, downstream)).get(1).alignment());
    }

    @Test
    public void testTiedAlignmentsAreMarkedAsRandomPick()
    {
        LiftedAlignment firstTranslocation = alignment(CHR_2, true, 1010);
        LiftedAlignment secondTranslocation = alignment(CHR_2, true, 5000);
        assertTrue(pick(true, supplementary(0, firstTranslocation, secondTranslocation)).get(1).randomTie());

        LiftedAlignment deletion = alignment(CHR_1, true, 1800);
        assertFalse(pick(true, supplementary(0, firstTranslocation, deletion)).get(1).randomTie());
    }

    @Test
    public void testUnplacedSupplementaryHasNoPick()
    {
        SAMRecord record = createSamRecordUnpaired("READ_01", CHR_1, 1500, "A".repeat(151), "94S57M", false, true, null);

        assertFalse(pick(true, LiftedRecord.buildUnmappedRecord(record)).containsKey(1));
    }

    // the alignment covers the primary's 57 clipped bases; on the reverse strand they sit at the CIGAR's right end
    private static LiftedAlignment alignment(final String chromosome, final boolean forwardStrand, final int position)
    {
        return new LiftedAlignment(chromosome, position, forwardStrand ? "94S57M" : "57M94S", 0, false, forwardStrand, null);
    }

    private static LiftedRecord supplementary(final int mapQuality, final LiftedAlignment... alignments)
    {
        LiftedAlignment main = alignments[0];
        SAMRecord record = createSamRecordUnpaired(
                "READ_01", main.liftedPosition().Chromosome, main.liftedPosition().Position,
                "A".repeat(cigarFromStr(main.liftedCigar()).getReadLength()), main.liftedCigar(), !main.forwardStrand(), true, null);
        return new LiftedRecord(record, mapQuality, 0, List.of(alignments));
    }

    private static Map<Integer, Selection> pick(final boolean forwardStrand, final LiftedRecord... supplementaries)
    {
        LiftedAlignment placement = new LiftedAlignment(CHR_1, 1001, "94M57S", 0, false, forwardStrand, null);
        SAMRecord record = createSamRecordUnpaired("READ_01", CHR_1, 1001, "A".repeat(151), "94M57S", !forwardStrand, false, null);

        List<LiftedRecord> liftedRecords = new ArrayList<>();
        liftedRecords.add(new LiftedRecord(record, 60, 0, List.of(placement)));
        liftedRecords.addAll(List.of(supplementaries));
        return SupplementaryAlignmentSelector.pickMainAlignments(placement, liftedRecords, 0);
    }
}
