package com.hartwig.hmftools.tars.liftback.emit;

import static com.hartwig.hmftools.common.bam.CigarUtils.cigarFromStr;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.MATE_CIGAR_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_CHROMOSOME_NAME;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_CIGAR;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_POSITION;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.SUPPLEMENTARY_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.UNMAP_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.XA_ATTRIBUTE;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_2;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.createSamRecord;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.createSamRecordUnpaired;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.flipFirstInPair;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import java.util.List;

import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

// Pair-side lookups (mateOf the opposite side) and the mate-field patch they feed.
public class LiftedMatePairTest
{
    @Test
    public void testMateOfReturnsTheOtherSide()
    {
        LiftedRecord first = mate(CHR_1, 100, "50M", false);
        LiftedRecord second = mate(CHR_1, 300, "50M", false);

        assertSame(second, new LiftedMatePair(first, second).mateOf(true));
        assertSame(first, new LiftedMatePair(first, second).mateOf(false));
        assertNull(new LiftedMatePair(first, null).mateOf(true));
    }

    @Test
    public void testUnmapReadFollowsRedux()
    {
        SAMRecord paired = read(true, CHR_1, 100, "50M", true);
        paired.setInferredInsertSize(350);
        paired.setAttribute(SUPPLEMENTARY_ATTRIBUTE, CHR_2 + ",200,+,20M30S,30,1;");
        paired.setAttribute(XA_ATTRIBUTE, CHR_2 + ",+1,50M,0;");

        LiftedMatePair.unmapRead(paired);

        assertTrue(paired.getReadUnmappedFlag());
        assertTrue("REDUX preserves the read strand", paired.getReadNegativeStrandFlag());
        assertEquals(CHR_1 + ":100", paired.getStringAttribute(UNMAP_ATTRIBUTE));
        assertEquals(CHR_1, paired.getReferenceName());
        assertEquals(100, paired.getAlignmentStart());
        assertEquals(SAMRecord.NO_ALIGNMENT_CIGAR, paired.getCigarString());
        assertEquals(0, paired.getMappingQuality());
        assertFalse(paired.getProperPairFlag());
        assertEquals(0, paired.getInferredInsertSize());
        assertNull(paired.getStringAttribute(SUPPLEMENTARY_ATTRIBUTE));
        assertEquals(CHR_2 + ",+1,50M,0;", paired.getStringAttribute(XA_ATTRIBUTE));

        SAMRecord unpaired = createSamRecordUnpaired("READ_01", CHR_1, 100, "A".repeat(50), "50M", false, false, null);

        LiftedMatePair.unmapRead(unpaired);

        assertEquals(SAMRecord.NO_ALIGNMENT_REFERENCE_NAME, unpaired.getReferenceName());
        assertEquals(SAMRecord.NO_ALIGNMENT_START, unpaired.getAlignmentStart());
    }

    @Test
    public void testMappedMateFields()
    {
        LiftedMatePair pair = new LiftedMatePair(null, mate(CHR_1, 400, "20M500N30M", true));

        SAMRecord r1 = read(true, CHR_1, 100, "50M", false);
        r1.setAttribute(MATE_CIGAR_ATTRIBUTE, "50M"); // stale pre-lift MC
        pair.patchMateFields(r1);

        assertEquals(CHR_1, r1.getMateReferenceName());
        assertEquals(400, r1.getMateAlignmentStart());
        assertTrue(r1.getMateNegativeStrandFlag());
        assertFalse(r1.getMateUnmappedFlag());
        assertEquals("20M500N30M", r1.getStringAttribute(MATE_CIGAR_ATTRIBUTE));
    }

    @Test
    public void testInsertSizeFromFivePrimeEnds()
    {
        SAMRecord leftmost = read(true, CHR_1, 100, "50M", false);
        new LiftedMatePair(null, mate(CHR_1, 400, "100M", true)).patchMateFields(leftmost);
        // leftmost R1 at 100, R2's 100M ends at 499 -> span = 400, positive on R1
        assertEquals(400, leftmost.getInferredInsertSize());

        SAMRecord rightmost = read(false, CHR_1, 400, "50M", true);
        new LiftedMatePair(mate(CHR_1, 100, "50M", false), null).patchMateFields(rightmost);
        // span = 449 - 100 + 1 = 350; R2 rightmost -> negative TLEN
        assertEquals(-350, rightmost.getInferredInsertSize());

        // Overlapping pair at same start: forward 5' (100) < reverse 5' (199), so forward read gets positive TLEN.
        SAMRecord overlapping = read(true, CHR_1, 100, "50M", false);
        new LiftedMatePair(null, mate(CHR_1, 100, "100M", true)).patchMateFields(overlapping);
        assertEquals(100, overlapping.getInferredInsertSize());

        // Regression: second-of-pair is the forward mate; TLEN sign must follow 5'-end position, not pair order.
        SAMRecord secondOfPairForward = read(false, CHR_1, 100, "117M34S", false);
        new LiftedMatePair(mate(CHR_1, 100, "39S112M", true), null).patchMateFields(secondOfPairForward);
        // forward 5'=100, reverse 5'=211 -> 211 - 100 + 1 = 112, positive on forward read
        assertEquals(112, secondOfPairForward.getInferredInsertSize());

        SAMRecord otherChromosome = read(true, CHR_1, 100, "50M", false);
        new LiftedMatePair(null, mate(CHR_2, 400, "50M", true)).patchMateFields(otherChromosome);
        assertEquals(0, otherChromosome.getInferredInsertSize());
        assertFalse(otherChromosome.getProperPairFlag());
    }

    @Test
    public void testUnmappedMate()
    {
        LiftedMatePair pair = new LiftedMatePair(null, LiftedRecord.buildUnmappedRecord(unmappedRead(false)));

        SAMRecord mapped = read(true, CHR_1, 100, "50M", false);
        mapped.setAttribute(MATE_CIGAR_ATTRIBUTE, "50M");
        pair.patchMateFields(mapped);

        assertTrue(mapped.getMateUnmappedFlag());
        // SAM rule: an unmapped mate is placed at the read's own position
        assertEquals(CHR_1, mapped.getMateReferenceName());
        assertEquals(100, mapped.getMateAlignmentStart());
        assertEquals(0, mapped.getInferredInsertSize());
        assertFalse(mapped.getProperPairFlag());
        assertNull(mapped.getStringAttribute(MATE_CIGAR_ATTRIBUTE));

        SAMRecord unmapped = unmappedRead(true);
        unmapped.setReferenceName(CHR_1);          // stale pre-lift placement from bwa
        unmapped.setAlignmentStart(100);
        pair.patchMateFields(unmapped);

        assertTrue(unmapped.getMateUnmappedFlag());
        assertEquals(SAMRecord.NO_ALIGNMENT_REFERENCE_NAME, unmapped.getReferenceName());
        assertEquals(SAMRecord.NO_ALIGNMENT_START, unmapped.getAlignmentStart());
        assertEquals(SAMRecord.NO_ALIGNMENT_REFERENCE_NAME, unmapped.getMateReferenceName());
        assertEquals(SAMRecord.NO_ALIGNMENT_START, unmapped.getMateAlignmentStart());
    }

    @Test
    public void testUnmappedReadWithMappedMateParkedAtMateLocus()
    {
        // An unmapped read is parked at its mapped mate's coordinates so the pair stays together in a coord-sorted BAM.
        LiftedMatePair pair = new LiftedMatePair(null, mate(CHR_1, 400, "50M", true));

        SAMRecord r1 = unmappedRead(true);
        pair.patchMateFields(r1);

        assertFalse(r1.getMateUnmappedFlag());
        assertEquals(CHR_1, r1.getMateReferenceName());
        assertEquals(400, r1.getMateAlignmentStart());
        assertEquals(CHR_1, r1.getReferenceName());
        assertEquals(400, r1.getAlignmentStart());
        assertEquals(0, r1.getInferredInsertSize());
        assertFalse(r1.getProperPairFlag());
    }

    @Test
    public void testPatchUnpairedRecordIsNoOp()
    {
        SAMRecord record = createSamRecordUnpaired("READ_01", CHR_1, 100, "A".repeat(50), "50M", false, false, null);

        // must not throw or attempt to read first-of-pair flag
        new LiftedMatePair(null, null).patchMateFields(record);
    }

    @Test
    public void testPairedReadWithoutItsMateIsRejected()
    {
        SAMRecord record = read(true, CHR_1, 100, "50M", false);

        assertThrows(IllegalStateException.class, () -> new LiftedMatePair(null, null).patchMateFields(record));
    }

    private static SAMRecord read(
            final boolean firstOfPair, final String chromosome, final int position, final String cigar, final boolean reversed)
    {
        SAMRecord record = createSamRecord(
                "READ_01", chromosome, position, "A".repeat(cigarFromStr(cigar).getReadLength()), cigar, chromosome, position, reversed,
                false, null);
        if(!firstOfPair)
        {
            flipFirstInPair(record);
        }
        return record;
    }

    private static SAMRecord unmappedRead(final boolean firstOfPair)
    {
        SAMRecord record = createSamRecord(
                "READ_01", NO_CHROMOSOME_NAME, NO_POSITION, "A".repeat(50), NO_CIGAR, NO_CHROMOSOME_NAME, NO_POSITION, false, false,
                null);
        if(!firstOfPair)
        {
            flipFirstInPair(record);
        }
        return record;
    }

    private static LiftedRecord mate(final String chromosome, final int position, final String cigar, final boolean reversed)
    {
        SAMRecord record = createSamRecordUnpaired(
                "READ_01", chromosome, position, "A".repeat(cigarFromStr(cigar).getReadLength()), cigar, reversed, false, null);
        return new LiftedRecord(record, 60, 0, List.of(new LiftedAlignment(chromosome, position, cigar, 0, false, !reversed, null)));
    }
}
