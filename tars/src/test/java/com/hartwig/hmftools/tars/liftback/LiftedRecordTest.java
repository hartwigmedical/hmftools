package com.hartwig.hmftools.tars.liftback;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_CHROMOSOME_NAME;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_CIGAR;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_POSITION;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.createSamRecordUnpaired;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.util.List;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

public class LiftedRecordTest
{
    @Test
    public void testPlacementReadFromTheIndexedAlignment()
    {
        SAMRecord record = createSamRecordUnpaired("READ_01", CHR_1, 1000, "A".repeat(50), "50M", false, false, null);
        LiftedAlignment first = new LiftedAlignment(CHR_1, 1000, "50M", 0, false, true, null);
        LiftedAlignment second = new LiftedAlignment(CHR_1, 5000, "20M100N30M", 0, false, true, null);
        LiftedRecord liftedRecord = new LiftedRecord(record, 60, 1, List.of(first, second));

        assertTrue(liftedRecord.hasPlacement());
        assertEquals(5000, liftedRecord.chosenPos());
        assertEquals("20M100N30M", liftedRecord.chosenCigar());
        assertTrue(liftedRecord.hasNCigar());

        LiftedAlignment replacement = new LiftedAlignment(CHR_1, 5000, "50M", 0, false, true, null);
        assertEquals(List.of(first, replacement), liftedRecord.withChosenAlignment(replacement).liftedAlignments());
    }

    @Test
    public void testUnmappedHasNoPlacement()
    {
        SAMRecord record = createSamRecordUnpaired(
                "READ_01", NO_CHROMOSOME_NAME, NO_POSITION, "A".repeat(50), NO_CIGAR, false, false, null);

        assertFalse(LiftedRecord.buildUnmappedRecord(record).hasPlacement());
    }
}
