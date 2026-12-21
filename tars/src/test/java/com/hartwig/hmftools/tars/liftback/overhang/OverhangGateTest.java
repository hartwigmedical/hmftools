package com.hartwig.hmftools.tars.liftback.overhang;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_2;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.createSamRecordUnpaired;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertSame;

import java.util.ArrayList;
import java.util.List;

import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.test.MockRefGenome;
import com.hartwig.hmftools.tars.liftback.EnsemblAnnotationIndex;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.merge.SpliceJunctions;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

// README Step 1: short terminal overhangs (<= 12M) are scored against the reference. With one junction and a soft clip,
// keep only if overhang AS > 5. With multiple junctions, keep if AS > 0; otherwise collapse only when read-through
// scores better. A single junction with no soft clip is left alone.
public class OverhangGateTest
{
    @Test
    public void testDeletionBesideJunctionMovesToSpliceSite()
    {
        // exon A ends CCAG, intron 21-120 is GT..AG, exon B starts AAG then CCC: the read skips AAG and uses the second AG,
        // and bwa slid the gap 2 bases left, across the join
        String exonA = "TTCTCTTCTCTTCTCTCCAG";
        String intron = "GT" + "A".repeat(96) + "AG";
        String exonB = "AAGCCCTCTCTTCTCC";
        LiftedAlignment placed = gateAlignment(exonA + intron + exonB, exonA + exonB.substring(3), "18M2D100N1D15M", 3);

        assertEquals("20M103N13M", placed.liftedCigar());
        assertEquals(0, placed.numMismatches());
    }

    @Test
    public void testInsertionBesideJunctionMovesIntoIntron()
    {
        // the read keeps the intron's first 3 bases GTA and splices at the GT after them
        String exonA = "TTCTCTTCTCTTCTCTCCTG";
        String intron = "GTAGT" + "A".repeat(92) + "CAG";
        String exonB = "CCCTCTCTTCTCCTC";
        LiftedAlignment placed = gateAlignment(exonA + intron + exonB, exonA + intron.substring(0, 3) + exonB, "20M3I100N15M", 3);

        assertEquals("23M97N15M", placed.liftedCigar());
        assertEquals(0, placed.numMismatches());
    }

    @Test
    public void testIndelBesideJunctionWithoutSpliceSiteIsKept()
    {
        String exonA = "TTCTCTTCTCTTCTCTCCTT";
        String intron = "GT" + "A".repeat(96) + "AG";

        // the read lacks exon B's first base C; moving the junction there ends it on GC, not a splice site
        String noSpliceSiteExonB = "CTGACCTCTCTTCTCC";
        LiftedAlignment noSpliceSite = gateAlignment(
                exonA + intron + noSpliceSiteExonB, exonA + noSpliceSiteExonB.substring(1), "20M100N1D15M", 1);
        assertEquals("20M100N1D15M", noSpliceSite.liftedCigar());

        // the read lacks exon B's first 2 bases AT; the moved junction reads GT-AT, AT-AC on the minus strand, so a
        // forward-strand transcript keeps the junction and the deletion
        String otherStrandExonB = "ATGACCTCTCTTCTCC";
        LiftedAlignment otherStrand = gateAlignment(
                exonA + intron + otherStrandExonB, exonA + otherStrandExonB.substring(2), "20M100N2D14M", 2);
        assertEquals("20M100N2D14M", otherStrand.liftedCigar());
    }

    @Test
    public void testInsertionAtEitherEndOfSplicedAlignmentIsKept()
    {
        String exonA = "TTCTCTTCTCTTCTCTCCTG";
        String intron = "GT" + "A".repeat(96) + "AG";
        String exonB = "CCCTCTCTTCTCCTC";
        String reference = exonA + intron + exonB;

        LiftedAlignment leadingInsertion = gateAlignment(reference, "G" + exonA + exonB, "1I20M100N15M", 1);
        assertEquals("1I20M100N15M", leadingInsertion.liftedCigar());

        LiftedAlignment trailingInsertion = gateAlignment(reference, exonA + exonB + "G", "20M100N15M1I", 1);
        assertEquals("20M100N15M1I", trailingInsertion.liftedCigar());
    }

    @Test
    public void testSoftclipAdjacentJunctionCases()
    {
        String exonA = "TTCTCTTCTCTTCTCTCCTG";
        String intron = "GT" + "A".repeat(96) + "AG";
        String exonB = "CCACCCTCTCTTCTCC";
        String reference = exonA + intron + exonB;

        // 6M scores above the soft-clip threshold, so the junction is kept.
        LiftedAlignment supported = gateAlignment(reference, exonA + exonB.substring(0, 6) + "GGGG", "20M100N6M4S", 0);
        assertEquals("20M100N6M4S", supported.liftedCigar());

        // 3M is below the threshold, so the N folds into the terminal soft clip.
        LiftedAlignment unsupported = gateAlignment(reference, exonA + "CTA" + "GGGGG", "20M100N3M5S", 1);
        assertEquals("20M8S", unsupported.liftedCigar());
        assertEquals(0, unsupported.numMismatches());

        // Long terminal anchors are trusted without scoring.
        LiftedAlignment longAnchor = gateAlignment(reference, exonA + "G".repeat(19), "20M100N15M4S", 15);
        assertEquals("20M100N15M4S", longAnchor.liftedCigar());

        // A single junction with no adjacent soft clip is bwa's call and is left alone.
        LiftedAlignment noSoftclip = gateAlignment(reference, exonA + "GGGG", "20M100N4M", 4);
        assertEquals("20M100N4M", noSoftclip.liftedCigar());

        // Leading collapse moves the start to the inner exon and converts the overhang to soft clip.
        String overhangExon = "TTCTC";
        String innerExon = "CCCTCTCTTCTCCTCTTCTC";
        LiftedAlignment leading = gateAlignment(
                overhangExon + intron + innerExon, "GGGG" + overhangExon + innerExon, "4S5M100N20M", 0);
        assertEquals("9S20M", leading.liftedCigar());
        assertEquals(106, leading.liftedPosition().Position);
    }

    @Test
    public void testMultiJunctionReadThroughCases()
    {
        String reference = "A".repeat(400);

        // Positive terminal-anchor score keeps a no-softclip multi-junction alignment.
        LiftedAlignment positiveAnchor = gateAlignment(reference, "A".repeat(29), "20M50N5M60N4M", 0);
        assertEquals("20M50N5M60N4M", positiveAnchor.liftedCigar());

        // If read-through is no better than the anchor, the junction is kept.
        LiftedAlignment readThroughNotBetter = gateAlignment(reference, "C".repeat(29), "20M50N5M60N4M", 29);
        assertEquals("20M50N5M60N4M", readThroughNotBetter.liftedCigar());

        // If read-through scores better, only the terminal N collapses.
        LiftedAlignment readThroughBetter = gateAlignment(
                "A".repeat(135) + "CCCC" + "A".repeat(261), "A".repeat(29), "20M50N5M60N4M", 4);
        assertEquals("20M50N9M", readThroughBetter.liftedCigar());
        assertEquals(0, readThroughBetter.numMismatches());

        // Once the terminal junction is kept, interior junctions behind it are not scored.
        LiftedAlignment terminalKept = gateAlignment(reference, "A".repeat(64), "20M50N4M60N40M", 0);
        assertEquals("20M50N4M60N40M", terminalKept.liftedCigar());

        LiftedAlignment softclipWithJunctions = gateAlignment(reference, "A".repeat(47), "4S3M50N20M60N20M", 0);
        assertEquals("4S3M50N20M60N20M", softclipWithJunctions.liftedCigar());

        LiftedAlignment bothOverhangs = gateAlignment(
                "A".repeat(100) + "CCC" + "A".repeat(40) + "CCC" + "A".repeat(257), "CCC" + "A".repeat(40) + "CCC",
                "3M100N40M200N3M", 6);
        assertEquals("46M", bothOverhangs.liftedCigar());
        assertEquals(101, bothOverhangs.liftedPosition().Position);
        assertEquals(0, bothOverhangs.numMismatches());
    }

    @Test
    public void testRecordDropsRepeatsAndAlternatesWithoutJunctions()
    {
        String exonA = "TTCTCTTCTCTTCTCTCCTG";
        String intron = "GT" + "A".repeat(96) + "AG";
        String reference = exonA + intron + "CCACCCGG" + "A".repeat(72) + exonA + intron + "CCTCGGTT";
        SAMRecord record = createSamRecordUnpaired("READ_01", CHR_1, 1, exonA + "CCTC" + "GGGG", "20M100N4M4S", false, false, null);
        List<LiftedAlignment> alignments = List.of(
                new LiftedAlignment(CHR_1, 1, "20M100N4M4S", 1, true, true, Orientation.FORWARD),
                new LiftedAlignment(CHR_1, 201, "20M100N6M2S", 0, true, true, Orientation.FORWARD),
                new LiftedAlignment(CHR_1, 201, "20M100N6M2S", 0, true, true, Orientation.FORWARD),
                new LiftedAlignment(CHR_1, 201, "20M100N4M4S", 0, true, true, Orientation.FORWARD));
        LiftedRecord unmapped = LiftedRecord.buildUnmappedRecord(record);
        List<LiftedRecord> liftedRecords = new ArrayList<>(List.of(new LiftedRecord(record, 0, 0, alignments), unmapped));

        gate(reference).collapseWeakOverhangs(liftedRecords);

        List<LiftedAlignment> gated = liftedRecords.get(0).liftedAlignments();
        assertEquals(2, gated.size());
        assertEquals("20M8S", gated.get(0).liftedCigar());
        assertEquals(201, gated.get(1).liftedPosition().Position);
        assertEquals("20M100N6M2S", gated.get(1).liftedCigar());
        assertSame(unmapped, liftedRecords.get(1));
    }

    @Test
    public void testRepeatIsSamePositionCigarAndStrand()
    {
        SAMRecord record = createSamRecordUnpaired("READ_01", CHR_1, 100, "A".repeat(50), "50M", false, false, null);
        LiftedAlignment own = new LiftedAlignment(CHR_1, 100, "50M", 0, false, true, null);
        LiftedAlignment ownFromTranscript = new LiftedAlignment(CHR_1, 100, "50M", 0, true, true, Orientation.FORWARD);
        LiftedAlignment otherCigar = new LiftedAlignment(CHR_1, 100, "45M5S", 0, true, true, Orientation.FORWARD);
        LiftedAlignment forward = new LiftedAlignment(CHR_2, 5000, "50M", 0, false, true, null);
        LiftedAlignment reverse = new LiftedAlignment(CHR_2, 5000, "50M", 0, false, false, null);
        List<LiftedRecord> liftedRecords = new ArrayList<>(List.of(
                new LiftedRecord(record, 0, 0, List.of(own, ownFromTranscript, otherCigar, forward, reverse))));

        gate("A".repeat(200)).collapseWeakOverhangs(liftedRecords);

        assertEquals(List.of(own, otherCigar, forward, reverse), liftedRecords.get(0).liftedAlignments());
    }

    private static OverhangGate gate(final String reference)
    {
        MockRefGenome refGenome = new MockRefGenome(true);
        refGenome.RefGenomeMap.put(CHR_1, reference);
        refGenome.ChromosomeLengths.put(CHR_1, reference.length());
        return new OverhangGate(refGenome, new SpliceJunctions(EnsemblAnnotationIndex.fromContigEntries(List.of()), refGenome));
    }

    private static LiftedAlignment gateAlignment(
            final String reference, final String readBases, final String cigar, final int numMismatches)
    {
        LiftedAlignment alignment = new LiftedAlignment(CHR_1, 1, cigar, numMismatches, true, true, Orientation.FORWARD);
        SAMRecord record = createSamRecordUnpaired("READ_01", CHR_1, 1, readBases, cigar, false, false, null);
        return gate(reference).collapseAlignmentOverhangs(alignment, record);
    }
}
