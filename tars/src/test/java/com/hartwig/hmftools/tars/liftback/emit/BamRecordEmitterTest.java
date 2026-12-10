package com.hartwig.hmftools.tars.liftback.emit;

import static com.hartwig.hmftools.common.bam.CigarUtils.cigarFromStr;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.ALIGNMENT_SCORE_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.MATE_CIGAR_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.MISMATCHES_AND_DELETIONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_CHROMOSOME_NAME;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_CIGAR;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_POSITION;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NUM_MUTATONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.SUPPLEMENTARY_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.UNMAP_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.XA_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.XS_ATTRIBUTE;
import static com.hartwig.hmftools.common.genome.region.Orientation.FORWARD;
import static com.hartwig.hmftools.common.genome.region.Orientation.REVERSE;
import static com.hartwig.hmftools.common.sequencing.UltimaBamUtils.ULTIMA_T0_TAG;
import static com.hartwig.hmftools.common.sequencing.UltimaBamUtils.ULTIMA_TP_TAG;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_2;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.createSamRecord;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.createSamRecordUnpaired;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.flipFirstInPair;
import static com.hartwig.hmftools.common.utils.Arrays.reverseArray;
import static com.hartwig.hmftools.tars.liftback.emit.BamRecordEmitter.applyResultToRecord;
import static com.hartwig.hmftools.tars.liftback.emit.BamRecordEmitter.buildSaTag;
import static com.hartwig.hmftools.tars.liftback.emit.BamRecordEmitter.exceedsMappingCap;
import static com.hartwig.hmftools.tars.liftback.emit.BamRecordEmitter.patchMateFields;
import static com.hartwig.hmftools.tars.liftback.emit.BamRecordEmitter.unmapRead;
import static com.hartwig.hmftools.tars.liftback.emit.BamRecordEmitter.xaTag;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.List;

import com.hartwig.hmftools.common.test.MockRefGenome;
import com.hartwig.hmftools.tars.liftback.EnsemblAnnotationIndex;
import com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.merge.SpliceJunctions;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

public class BamRecordEmitterTest
{
    private static final String REF_BASES = "A".repeat(1000);

    private final BamRecordEmitter mEmitter;

    public BamRecordEmitterTest()
    {
        MockRefGenome refGenome = new MockRefGenome(true);
        refGenome.RefGenomeMap.put(CHR_1, REF_BASES);
        refGenome.ChromosomeLengths.put(CHR_1, REF_BASES.length());
        mEmitter = new BamRecordEmitter(
                new SpliceJunctions(EnsemblAnnotationIndex.fromContigEntries(List.of()), refGenome), new GenomicAlignmentScorer(refGenome),
                null);
    }

    @Test
    public void testRecordTakesTheChosenAlignment()
    {
        LiftedAlignment own = new LiftedAlignment(CHR_1, 500, "100M", 0, false, true, null);
        LiftedAlignment chosen = new LiftedAlignment(CHR_1, 150, "50M100N50M", 1, true, true, FORWARD).withGenomicScore(95);
        SAMRecord record = record(own, 60);
        record.setAttribute(MISMATCHES_AND_DELETIONS_ATTRIBUTE, "100");

        applyResultToRecord(new LiftedRecord(record, 0, 1, List.of(own, chosen)));

        assertEquals(CHR_1, record.getReferenceName());
        assertEquals(150, record.getAlignmentStart());
        assertEquals("50M100N50M", record.getCigarString());
        assertFalse(record.getReadNegativeStrandFlag());
        assertEquals(0, record.getMappingQuality());
        assertEquals(CHR_1 + ",+500,100M,0;", record.getStringAttribute(XA_ATTRIBUTE));
        assertEquals(Integer.valueOf(95), record.getIntegerAttribute(ALIGNMENT_SCORE_ATTRIBUTE));
        assertEquals(Integer.valueOf(1), record.getIntegerAttribute(NUM_MUTATONS_ATTRIBUTE));
        assertNull(record.getAttribute(MISMATCHES_AND_DELETIONS_ATTRIBUTE));
    }

    @Test
    public void testXsTagHoldsTheTranscriptStrandOfASplicedAlignment()
    {
        LiftedAlignment splicedForward = new LiftedAlignment(CHR_1, 150, "50M100N50M", 0, true, true, FORWARD);
        SAMRecord splicedForwardRecord = record(splicedForward, 60);
        applyResultToRecord(new LiftedRecord(splicedForwardRecord, 60, 0, List.of(splicedForward)));
        assertEquals(Character.valueOf('+'), splicedForwardRecord.getAttribute(XS_ATTRIBUTE));

        LiftedAlignment splicedReverse = new LiftedAlignment(CHR_1, 150, "50M100N50M", 0, true, true, REVERSE);
        SAMRecord splicedReverseRecord = record(splicedReverse, 60);
        applyResultToRecord(new LiftedRecord(splicedReverseRecord, 60, 0, List.of(splicedReverse)));
        assertEquals(Character.valueOf('-'), splicedReverseRecord.getAttribute(XS_ATTRIBUTE));

        LiftedAlignment splicedWithoutStrand = new LiftedAlignment(CHR_1, 150, "50M100N50M", 0, false, true, null);
        SAMRecord splicedWithoutStrandRecord = record(splicedWithoutStrand, 60);
        applyResultToRecord(new LiftedRecord(splicedWithoutStrandRecord, 60, 0, List.of(splicedWithoutStrand)));
        assertNull(splicedWithoutStrandRecord.getAttribute(XS_ATTRIBUTE));

        LiftedAlignment unspliced = new LiftedAlignment(CHR_1, 150, "100M", 0, true, true, FORWARD);
        SAMRecord unsplicedRecord = record(unspliced, 60);
        applyResultToRecord(new LiftedRecord(unsplicedRecord, 60, 0, List.of(unspliced)));
        assertNull(unsplicedRecord.getAttribute(XS_ATTRIBUTE));
    }

    @Test
    public void testXaTagListsAlternatesAwayFromTheChosenAlignment()
    {
        LiftedAlignment chosen = new LiftedAlignment(CHR_1, 150, "50M100N50M", 0, true, true, FORWARD);
        assertNull(xaTag(new LiftedRecord(record(chosen, 60), 60, 0, List.of(chosen))));

        LiftedAlignment otherLocus = new LiftedAlignment(CHR_2, 5000, "100M", 2, false, false, null);
        assertEquals(CHR_2 + ",-5000,100M,2;", xaTag(new LiftedRecord(record(chosen, 0), 0, 0, List.of(chosen, otherLocus))));

        LiftedAlignment overlapping = new LiftedAlignment(CHR_1, 150, "50M50S", 0, false, true, null);
        assertNull(xaTag(new LiftedRecord(record(chosen, 0), 0, 0, List.of(chosen, overlapping))));
    }

    @Test
    public void testStrandSwapReversesPerBaseFields()
    {
        LiftedAlignment chosen = new LiftedAlignment(CHR_1, 150, "50M100N50M", 0, true, true, FORWARD);

        LiftedAlignment reverse = new LiftedAlignment(CHR_1, 500, "100M", 0, false, false, null);
        SAMRecord reverseRecord = record(reverse, 0);
        reverseRecord.setReadBases(("A".repeat(99) + "C").getBytes());
        byte[] quals = new byte[100];
        byte[] tpValues = new byte[100];
        StringBuilder t0Values = new StringBuilder();
        for(int i = 0; i < 100; ++i)
        {
            quals[i] = (byte) (i % 40);
            tpValues[i] = (byte) (i % 3 - 1);
            t0Values.append((char) ('!' + i % 40));
        }
        reverseRecord.setBaseQualities(quals.clone());
        reverseRecord.setAttribute(ULTIMA_TP_TAG, tpValues.clone());
        reverseRecord.setAttribute(ULTIMA_T0_TAG, t0Values.toString());

        applyResultToRecord(new LiftedRecord(reverseRecord, 0, 1, List.of(reverse, chosen)));

        assertFalse(reverseRecord.getReadNegativeStrandFlag());
        assertEquals("G" + "T".repeat(99), reverseRecord.getReadString());
        assertArrayEquals(reverseArray(quals), reverseRecord.getBaseQualities());
        assertArrayEquals(reverseArray(tpValues), reverseRecord.getByteArrayAttribute(ULTIMA_TP_TAG));
        assertEquals(t0Values.reverse().toString(), reverseRecord.getStringAttribute(ULTIMA_T0_TAG));

        LiftedAlignment forward = new LiftedAlignment(CHR_1, 500, "100M", 0, false, true, null);
        SAMRecord forwardRecord = record(forward, 0);
        forwardRecord.setReadBases(("A".repeat(99) + "C").getBytes());

        applyResultToRecord(new LiftedRecord(forwardRecord, 0, 1, List.of(forward, chosen)));

        assertEquals("A".repeat(99) + "C", forwardRecord.getReadString());
    }

    @Test
    public void testUnplacedRecordIsUnmapped()
    {
        SAMRecord mapped = createSamRecordUnpaired("READ_01", CHR_1, 1000, "A".repeat(50), "50M", false, false, null);
        applyResultToRecord(LiftedRecord.buildUnmappedRecord(mapped));
        assertTrue(mapped.getReadUnmappedFlag());
        assertEquals(CHR_1 + ":1000", mapped.getStringAttribute(UNMAP_ATTRIBUTE));

        SAMRecord unmapped = createSamRecordUnpaired(
                "READ_01", NO_CHROMOSOME_NAME, NO_POSITION, "A".repeat(50), NO_CIGAR, false, false, null);
        applyResultToRecord(LiftedRecord.buildUnmappedRecord(unmapped));
        assertTrue(unmapped.getReadUnmappedFlag());
        assertNull(unmapped.getStringAttribute(UNMAP_ATTRIBUTE));
    }

    @Test
    public void testSaTagListsTheOtherEmittedRecords()
    {
        SAMRecord primary = createSamRecordUnpaired("READ_01", CHR_1, 100, "A".repeat(50), "50M", false, false, null);
        primary.setMappingQuality(55);
        primary.setAttribute(NUM_MUTATONS_ATTRIBUTE, 1);
        SAMRecord supplementary = createSamRecordUnpaired("READ_01", CHR_1, 250, "A".repeat(50), "30M20S", true, true, null);
        supplementary.setMappingQuality(42);
        supplementary.setAttribute(NUM_MUTATONS_ATTRIBUTE, 3);
        SAMRecord sibling = createSamRecordUnpaired("READ_01", CHR_1, 400, "A".repeat(50), "20S30M", true, true, null);
        sibling.setMappingQuality(41);
        sibling.setAttribute(NUM_MUTATONS_ATTRIBUTE, 4);
        SAMRecord dropped = createSamRecordUnpaired("READ_01", CHR_1, 800, "A".repeat(50), "25M25S", false, true, null);
        List<LiftedRecord> liftedRecords = liftedRecords(primary, supplementary, sibling, dropped);
        boolean[] willEmit = { true, true, true, false };

        assertEquals(CHR_1 + ",250,-,30M20S,42,3;" + CHR_1 + ",400,-,20S30M,41,4", buildSaTag(liftedRecords, willEmit, 0));
        assertEquals(CHR_1 + ",100,+,50M,55,1;" + CHR_1 + ",400,-,20S30M,41,4", buildSaTag(liftedRecords, willEmit, 1));
        assertNull(buildSaTag(liftedRecords(primary, dropped), new boolean[] { true, false }, 0));
    }

    @Test
    public void testExceedsMappingCap()
    {
        LiftedAlignment genomic = new LiftedAlignment(CHR_1, 500, "100M", 0, false, true, null);
        assertFalse(exceedsMappingCap(new LiftedRecord(record(genomic, 60), 60, 0, List.of(genomic))));
        assertTrue(exceedsMappingCap(new LiftedRecord(record(genomic, 0), 0, 0, List.of(genomic))));

        // Transcript hits may collapse to one genomic locus, so the genomic over-cap rule does not apply.
        LiftedAlignment fromTranscript = new LiftedAlignment(CHR_1, 150, "50M100N50M", 0, true, true, FORWARD);
        assertFalse(exceedsMappingCap(new LiftedRecord(record(fromTranscript, 0), 60, 0, List.of(fromTranscript))));

        LiftedAlignment alternate = new LiftedAlignment(CHR_2, 5000, "100M", 0, false, true, null);
        SAMRecord multimapper = record(genomic, 0);
        multimapper.setAttribute(XA_ATTRIBUTE, alternate.toXaEntry());
        assertFalse(exceedsMappingCap(new LiftedRecord(multimapper, 0, 0, List.of(genomic, alternate))));
    }

    @Test
    public void testAlignmentScoreFromBwaUnlessPlacementChanged()
    {
        LiftedAlignment unchanged = new LiftedAlignment(CHR_1, 100, "50M", 0, false, true, null);
        SAMRecord unchangedRecord = record(unchanged, 60);
        unchangedRecord.setAttribute(ALIGNMENT_SCORE_ATTRIBUTE, 45);
        assertEquals(Integer.valueOf(45), emittedAlignmentScore(new LiftedRecord(unchangedRecord, 60, 0, List.of(unchanged))));

        LiftedAlignment scoredBySelection = new LiftedAlignment(CHR_1, 100, "45M5S", 0, false, true, null).withGenomicScore(42);
        SAMRecord scoredBySelectionRecord = record(unchanged, 60);
        assertEquals(
                Integer.valueOf(42), emittedAlignmentScore(new LiftedRecord(scoredBySelectionRecord, 60, 0, List.of(scoredBySelection))));

        LiftedAlignment changed = new LiftedAlignment(CHR_1, 100, "45M5S", 0, false, true, null);
        SAMRecord changedRecord = record(unchanged, 60);
        assertEquals(Integer.valueOf(45), emittedAlignmentScore(new LiftedRecord(changedRecord, 60, 0, List.of(changed))));

        LiftedAlignment fromTranscript = new LiftedAlignment(CHR_1, 100, "50M", 0, true, true, FORWARD);
        SAMRecord fromTranscriptRecord = record(fromTranscript, 60);
        fromTranscriptRecord.setAttribute(ALIGNMENT_SCORE_ATTRIBUTE, 45);
        assertEquals(Integer.valueOf(50), emittedAlignmentScore(new LiftedRecord(fromTranscriptRecord, 60, 0, List.of(fromTranscript))));
    }

    private Integer emittedAlignmentScore(final LiftedRecord lifted)
    {
        List<SAMRecord> emitted = new ArrayList<>();
        mEmitter.emit(List.of(lifted), List.of(), emitted::add);
        return emitted.get(0).getIntegerAttribute(ALIGNMENT_SCORE_ATTRIBUTE);
    }

    @Test
    public void testUnmapReadFollowsRedux()
    {
        SAMRecord paired = read(true, CHR_1, 100, "50M", true);
        paired.setInferredInsertSize(350);
        paired.setAttribute(SUPPLEMENTARY_ATTRIBUTE, CHR_2 + ",200,+,20M30S,30,1;");
        paired.setAttribute(XA_ATTRIBUTE, CHR_2 + ",+1,50M,0;");

        unmapRead(paired);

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

        unmapRead(unpaired);

        assertEquals(SAMRecord.NO_ALIGNMENT_REFERENCE_NAME, unpaired.getReferenceName());
        assertEquals(SAMRecord.NO_ALIGNMENT_START, unpaired.getAlignmentStart());
    }

    @Test
    public void testMappedMateFields()
    {
        SAMRecord r1 = read(true, CHR_1, 100, "50M", false);
        r1.setAttribute(MATE_CIGAR_ATTRIBUTE, "50M"); // stale pre-lift MC
        patchMateFields(r1, mate(CHR_1, 400, "20M500N30M", true));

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
        patchMateFields(leftmost, mate(CHR_1, 400, "100M", true));
        // leftmost R1 at 100, R2's 100M ends at 499 -> span = 400, positive on R1
        assertEquals(400, leftmost.getInferredInsertSize());

        SAMRecord rightmost = read(false, CHR_1, 400, "50M", true);
        patchMateFields(rightmost, mate(CHR_1, 100, "50M", false));
        // span = 449 - 100 + 1 = 350; R2 rightmost -> negative TLEN
        assertEquals(-350, rightmost.getInferredInsertSize());

        // Overlapping pair at same start: forward 5' (100) < reverse 5' (199), so forward read gets positive TLEN.
        SAMRecord overlapping = read(true, CHR_1, 100, "50M", false);
        patchMateFields(overlapping, mate(CHR_1, 100, "100M", true));
        assertEquals(100, overlapping.getInferredInsertSize());

        // Regression: second-of-pair is the forward mate; TLEN sign must follow 5'-end position, not pair order.
        SAMRecord secondOfPairForward = read(false, CHR_1, 100, "117M34S", false);
        patchMateFields(secondOfPairForward, mate(CHR_1, 100, "39S112M", true));
        // forward 5'=100, reverse 5'=211 -> 211 - 100 + 1 = 112, positive on forward read
        assertEquals(112, secondOfPairForward.getInferredInsertSize());

        SAMRecord otherChromosome = read(true, CHR_1, 100, "50M", false);
        patchMateFields(otherChromosome, mate(CHR_2, 400, "50M", true));
        assertEquals(0, otherChromosome.getInferredInsertSize());
        assertFalse(otherChromosome.getProperPairFlag());
    }

    @Test
    public void testUnmappedMate()
    {
        LiftedRecord unmappedMate = LiftedRecord.buildUnmappedRecord(unmappedRead(false));

        SAMRecord mapped = read(true, CHR_1, 100, "50M", false);
        mapped.setAttribute(MATE_CIGAR_ATTRIBUTE, "50M");
        patchMateFields(mapped, unmappedMate);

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
        patchMateFields(unmapped, unmappedMate);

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
        SAMRecord r1 = unmappedRead(true);
        patchMateFields(r1, mate(CHR_1, 400, "50M", true));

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

        // must not throw
        patchMateFields(record, null);
    }

    @Test
    public void testPairedReadWithoutItsMateIsRejected()
    {
        SAMRecord record = read(true, CHR_1, 100, "50M", false);

        assertThrows(IllegalStateException.class, () -> patchMateFields(record, null));
    }

    private static SAMRecord record(final LiftedAlignment own, final int mapQuality)
    {
        SAMRecord record = createSamRecordUnpaired(
                "READ_01", own.liftedPosition().Chromosome, own.liftedPosition().Position,
                "A".repeat(cigarFromStr(own.liftedCigar()).getReadLength()), own.liftedCigar(), !own.forwardStrand(), false, null);
        record.setMappingQuality(mapQuality);
        record.setAttribute(ALIGNMENT_SCORE_ATTRIBUTE, 50);
        record.setAttribute(XS_ATTRIBUTE, 20);
        record.setAttribute(NUM_MUTATONS_ATTRIBUTE, own.numMismatches());
        return record;
    }

    private static List<LiftedRecord> liftedRecords(final SAMRecord... records)
    {
        List<LiftedRecord> liftedRecords = new ArrayList<>();
        for(SAMRecord record : records)
        {
            LiftedAlignment own = new LiftedAlignment(
                    record.getReferenceName(), record.getAlignmentStart(), record.getCigarString(), 0, false,
                    !record.getReadNegativeStrandFlag(), null);
            liftedRecords.add(new LiftedRecord(record, record.getMappingQuality(), 0, List.of(own)));
        }
        return liftedRecords;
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
