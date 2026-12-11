package com.hartwig.hmftools.tars.liftback;

import static com.hartwig.hmftools.common.bam.CigarUtils.cigarFromStr;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.createSamRecordUnpaired;
import static com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer.bestScoringPrefixLength;
import static com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer.editDistance;
import static com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer.genomicAlignmentScore;
import static com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer.referenceBases;
import static com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer.requiresRescore;
import static com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer.ungappedScore;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import java.util.List;

import com.hartwig.hmftools.common.test.MockRefGenome;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

public class GenomicAlignmentScorerTest
{
    private static final String REF_BASES = "A".repeat(200) + "T".repeat(50);

    private final MockRefGenome mRefGenome;
    private final GenomicAlignmentScorer mScorer;

    public GenomicAlignmentScorerTest()
    {
        mRefGenome = new MockRefGenome(true);
        mRefGenome.RefGenomeMap.put(CHR_1, REF_BASES);
        mRefGenome.ChromosomeLengths.put(CHR_1, REF_BASES.length());
        mScorer = new GenomicAlignmentScorer(mRefGenome);
    }

    @Test
    public void testScoresPlacementsInGenomeSpaceOnTheirOwnStrands()
    {
        SAMRecord record = createSamRecordUnpaired("READ_01", CHR_1, 1, "A".repeat(50), "50M", false, false, null);
        LiftedAlignment forward = new LiftedAlignment(CHR_1, 1, "50M", 0, false, true, null);
        LiftedAlignment reverse = new LiftedAlignment(CHR_1, 201, "50M", 0, false, false, null);

        List<LiftedAlignment> scored = mScorer.scoreAlignments(List.of(forward, reverse), record);

        assertEquals(Integer.valueOf(50), scored.get(0).genomicScore());
        assertEquals(Integer.valueOf(50), scored.get(1).genomicScore());
    }

    @Test
    public void testCigarNeedingMoreBasesThanTheReadIsRejected()
    {
        SAMRecord record = createSamRecordUnpaired("READ_01", CHR_1, 1, "A".repeat(8), "8M", false, false, null);
        LiftedAlignment alignment = new LiftedAlignment(CHR_1, 1, "10M", 0, false, true, null);

        assertThrows(IllegalStateException.class, () -> mScorer.scoreRecord(alignment, record));
    }

    @Test
    public void testEditDistanceFromCigar()
    {
        assertEquals(1, editDistance(mRefGenome, CHR_1, 1, cigarFromStr("10M"), "AAAACAAAAA".getBytes()));
        assertEquals(2, editDistance(mRefGenome, CHR_1, 1, cigarFromStr("5M2D5M"), "AAAAAAAAAA".getBytes()));
        assertEquals(2, editDistance(mRefGenome, CHR_1, 1, cigarFromStr("5M2I3M"), "AAAAAAAAAA".getBytes()));
        assertEquals(0, editDistance(mRefGenome, CHR_1, 1, cigarFromStr("5M100N5M"), "AAAAAAAAAA".getBytes()));
        assertEquals(0, editDistance(mRefGenome, CHR_1, 1, cigarFromStr("3S7M"), "CCCAAAAAAA".getBytes()));

        SAMRecord record = createSamRecordUnpaired("READ_01", CHR_1, 1, "A".repeat(10), "10M", false, false, null);
        LiftedAlignment reverse = new LiftedAlignment(CHR_1, 201, "10M", 0, false, false, null);
        assertEquals(0, mScorer.editDistance(reverse, record));
    }

    @Test
    public void testScoresGenomicPlacementFromCigar()
    {
        assertEquals(5, genomicAlignmentScore(mRefGenome, CHR_1, 1, cigarFromStr("10M"), "AAAACAAAAA".getBytes()));
        assertEquals(2, genomicAlignmentScore(mRefGenome, CHR_1, 1, cigarFromStr("5M2D5M"), "AAAAAAAAAA".getBytes()));
        assertEquals(0, genomicAlignmentScore(mRefGenome, CHR_1, 1, cigarFromStr("5M2I3M"), "AAAAAAAAAA".getBytes()));
        assertEquals(10, genomicAlignmentScore(mRefGenome, CHR_1, 1, cigarFromStr("5M100N5M"), "AAAAAAAAAA".getBytes()));
        assertEquals(7, genomicAlignmentScore(mRefGenome, CHR_1, 1, cigarFromStr("3S7M"), "AAAAAAAAAA".getBytes()));
        assertEquals(10, genomicAlignmentScore(mRefGenome, CHR_1, 1, cigarFromStr("10="), "AAAAAAAAAA".getBytes()));
        assertEquals(10, genomicAlignmentScore(mRefGenome, CHR_1, 1, cigarFromStr("10X"), "AAAAAAAAAA".getBytes()));
    }

    @Test
    public void testReferenceWindowsUseOneBasedInclusiveCoordinates()
    {
        assertArrayEquals("AATT".getBytes(), referenceBases(mRefGenome, CHR_1, 199, 202));
        assertArrayEquals("TT".getBytes(), referenceBases(mRefGenome, CHR_1, 249, 250));
        assertThrows(IllegalStateException.class, () -> referenceBases(mRefGenome, CHR_1, 0, 3));
        assertThrows(IllegalStateException.class, () -> referenceBases(mRefGenome, CHR_1, 249, 251));
        assertThrows(IllegalStateException.class, () -> referenceBases(mRefGenome, CHR_1, 4, 3));
    }

    @Test
    public void testRequiresRescoreCases()
    {
        SAMRecord record = createSamRecordUnpaired("READ_01", CHR_1, 1, "A".repeat(100), "100M", false, false, null);

        LiftedAlignment intronAdded = new LiftedAlignment(CHR_1, 1, "50M100N50M", 0, false, true, null);
        assertFalse(requiresRescore(new LiftedRecord(record, 60, 0, List.of(intronAdded))));

        LiftedAlignment operationsChanged = new LiftedAlignment(CHR_1, 1, "95M5S", 0, false, true, null);
        assertTrue(requiresRescore(new LiftedRecord(record, 60, 0, List.of(operationsChanged))));

        LiftedAlignment fromTxContig = new LiftedAlignment(CHR_1, 1, "100M", 0, true, true, null);
        assertTrue(requiresRescore(new LiftedRecord(record, 60, 0, List.of(fromTxContig))));

        LiftedAlignment own = new LiftedAlignment(CHR_1, 1, "100M", 0, false, true, null);
        LiftedAlignment alternate = new LiftedAlignment(CHR_1, 101, "100M", 0, false, true, null);
        assertTrue(requiresRescore(new LiftedRecord(record, 60, 1, List.of(own, alternate))));

        SAMRecord reverseRecord = createSamRecordUnpaired("READ_01", CHR_1, 1, "A".repeat(50), "10S40M", true, false, null);
        LiftedAlignment strandFlipped = new LiftedAlignment(CHR_1, 1, "40M10S", 0, false, true, null);
        assertFalse(requiresRescore(new LiftedRecord(reverseRecord, 60, 0, List.of(strandFlipped))));
    }

    @Test
    public void testScoresShortOverhangsLikeBwaMem()
    {
        byte[] reference = "A".repeat(10).getBytes();

        // TARS keeps a short anchor only when its recomputed bwa-mem score reaches the overhang threshold.
        assertEquals(5, ungappedScore(("A".repeat(9) + "C").getBytes(), reference));

        assertEquals(5, bestScoringPrefixLength(("A".repeat(5) + "C".repeat(3)).getBytes(), reference));

        assertEquals(0, bestScoringPrefixLength("C".repeat(5).getBytes(), reference));

        // keep extending past an internal mismatch when later matches recover the best score
        assertEquals(10, bestScoringPrefixLength(("A".repeat(5) + "C" + "A".repeat(4)).getBytes(), reference));
    }
}
