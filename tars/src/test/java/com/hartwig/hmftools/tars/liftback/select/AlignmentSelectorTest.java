package com.hartwig.hmftools.tars.liftback.select;

import static com.hartwig.hmftools.common.bam.CigarUtils.cigarFromStr;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.ALIGNMENT_SCORE_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.XS_ATTRIBUTE;
import static com.hartwig.hmftools.common.genome.region.Orientation.FORWARD;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_2;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.createSamRecordUnpaired;
import static com.hartwig.hmftools.tars.liftback.select.AlignmentSelector.choosePair;
import static com.hartwig.hmftools.tars.liftback.select.AlignmentSelector.choosePrimaryAlignment;
import static com.hartwig.hmftools.tars.liftback.select.AlignmentSelector.countDistinctLoci;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.common.test.MockRefGenome;
import com.hartwig.hmftools.tars.common.ContigEntry;
import com.hartwig.hmftools.tars.liftback.EnsemblAnnotationIndex;
import com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.select.AlignmentSelector.PairSelection;
import com.hartwig.hmftools.tars.liftback.select.AlignmentSelector.Selection;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

public class AlignmentSelectorTest
{
    private static final String REF_BASES = "A".repeat(4000);

    private final AlignmentSelector mSelector;

    public AlignmentSelectorTest()
    {
        MockRefGenome refGenome = new MockRefGenome(true);
        refGenome.RefGenomeMap.put(CHR_1, REF_BASES);
        refGenome.ChromosomeLengths.put(CHR_1, REF_BASES.length());

        ContigEntry transcript = ContigEntry.annotationOnly("g", "gn", "tn", CHR_1, 1, List.of(new BaseRegion(1400, 1700)));
        mSelector = new AlignmentSelector(
                EnsemblAnnotationIndex.fromContigEntries(List.of(transcript)), new GenomicAlignmentScorer(refGenome));
    }

    @Test
    public void testBwaAlignmentKept()
    {
        LiftedAlignment clipped = new LiftedAlignment(CHR_1, 100, "50M50S", 0, false, true, null);
        LiftedAlignment spliced = new LiftedAlignment(CHR_1, 100, "50M100N50M", 0, true, true, FORWARD);

        List<LiftedAlignment> onlyPlacement = List.of(clipped);
        assertEquals(new Selection(clipped, false), choosePrimaryAlignment(0, onlyPlacement, 0));

        List<LiftedAlignment> positiveMapQuality = List.of(clipped.withGenomicScore(10), spliced.withGenomicScore(99));
        assertEquals(new Selection(positiveMapQuality.get(0), false), choosePrimaryAlignment(60, positiveMapQuality, 0));

        LiftedAlignment merged = clipped.withSupplementaryMerge(
                100, "50M400N50M", List.of(1), List.of(new ChrBaseRegion(CHR_1, 150, 549)), 60, null);
        List<LiftedAlignment> positiveMapQualityWithMerge = List.of(clipped.withGenomicScore(50), merged.withGenomicScore(100));
        assertEquals(new Selection(positiveMapQualityWithMerge.get(1), false), choosePrimaryAlignment(60, positiveMapQualityWithMerge, 0));
    }

    @Test
    public void testHighestGenomicScoreWins()
    {
        LiftedAlignment clipped = new LiftedAlignment(CHR_1, 100, "50M50S", 0, false, true, null);
        LiftedAlignment spliced = new LiftedAlignment(CHR_1, 100, "50M100N50M", 0, true, true, FORWARD);

        List<LiftedAlignment> clippedScoresHigher = List.of(clipped.withGenomicScore(90), spliced.withGenomicScore(50));
        assertEquals(new Selection(clippedScoresHigher.get(0), false), choosePrimaryAlignment(0, clippedScoresHigher, 1));

        List<LiftedAlignment> splicedScoresHigher = List.of(clipped.withGenomicScore(40), spliced.withGenomicScore(88));
        assertEquals(new Selection(splicedScoresHigher.get(1), false), choosePrimaryAlignment(0, splicedScoresHigher, 0));
    }

    @Test
    public void testScoreTieBreaks()
    {
        LiftedAlignment clipped = new LiftedAlignment(CHR_1, 100, "50M50S", 0, false, true, null);
        LiftedAlignment spliced = new LiftedAlignment(CHR_1, 100, "50M100N50M", 0, true, true, FORWARD);

        LiftedAlignment merged = clipped.withSupplementaryMerge(
                100, "50M400N50M", List.of(1), List.of(new ChrBaseRegion(CHR_1, 150, 549)), 60, null);
        List<LiftedAlignment> mergeOverUnmerged = List.of(clipped.withGenomicScore(100), merged.withGenomicScore(100));
        assertEquals(new Selection(mergeOverUnmerged.get(1), false), choosePrimaryAlignment(0, mergeOverUnmerged, 0));

        List<LiftedAlignment> junctionOverSoftClip = List.of(clipped.withGenomicScore(80), spliced.withGenomicScore(80));
        assertEquals(new Selection(junctionOverSoftClip.get(1), false), choosePrimaryAlignment(0, junctionOverSoftClip, 0));

        LiftedAlignment splicedElsewhere = new LiftedAlignment(CHR_2, 200, "50M100N50M", 0, true, true, FORWARD);
        List<LiftedAlignment> seededRandom = List.of(clipped.withGenomicScore(80), splicedElsewhere.withGenomicScore(80));
        assertEquals(new Selection(seededRandom.get(0), true), choosePrimaryAlignment(0, seededRandom, 0));
        assertEquals(new Selection(seededRandom.get(1), true), choosePrimaryAlignment(0, seededRandom, 1));

        LiftedAlignment unclipped = new LiftedAlignment(CHR_1, 100, "100M", 0, false, true, null);
        LiftedAlignment unclippedFromTranscript = new LiftedAlignment(CHR_1, 100, "100M", 0, true, true, FORWARD);
        List<LiftedAlignment> repeatsCountOnce = List.of(
                unclipped.withGenomicScore(100), unclippedFromTranscript.withGenomicScore(100), spliced.withGenomicScore(100));
        assertEquals(new Selection(repeatsCountOnce.get(2), true), choosePrimaryAlignment(0, repeatsCountOnce, 1));
    }

    @Test
    public void testPairPriority()
    {
        LiftedAlignment close = new LiftedAlignment(CHR_1, 100, "52M", 0, false, true, null).withGenomicScore(50);
        LiftedAlignment distant = new LiftedAlignment(CHR_1, 500_000, "52M", 0, false, true, null).withGenomicScore(100);
        LiftedAlignment closeMate = new LiftedAlignment(CHR_1, 250, "52M", 0, false, true, null).withGenomicScore(100);
        assertEquals(close, choosePair(0, List.of(close, distant), 0, List.of(closeMate), 0).first().alignment());

        LiftedAlignment deletion = new LiftedAlignment(CHR_1, 100, "100M", 0, false, true, null).withGenomicScore(100);
        LiftedAlignment local = new LiftedAlignment(CHR_1, 100_000, "100M", 0, false, true, null).withGenomicScore(100);
        LiftedAlignment localMate = new LiftedAlignment(CHR_1, 100_050, "100M", 0, false, false, null);
        assertEquals(local, choosePair(0, List.of(deletion, local), 60, List.of(localMate), 0).first().alignment());

        LiftedAlignment duplication = new LiftedAlignment(CHR_1, 12_000, "100M", 0, false, true, null).withGenomicScore(100);
        LiftedAlignment reverseMate = new LiftedAlignment(CHR_1, 10_000, "100M", 0, false, false, null);
        assertEquals(deletion, choosePair(0, List.of(deletion, duplication), 60, List.of(reverseMate), 0).first().alignment());

        LiftedAlignment inversion = new LiftedAlignment(CHR_1, 998_000, "100M", 0, false, false, null).withGenomicScore(100);
        LiftedAlignment megabaseMate = new LiftedAlignment(CHR_1, 1_000_199, "100M", 0, false, false, null);
        assertEquals(deletion, choosePair(0, List.of(inversion, deletion), 60, List.of(megabaseMate), 0).first().alignment());

        LiftedAlignment deletionPastMegabase = new LiftedAlignment(CHR_1, 99, "100M", 0, false, true, null).withGenomicScore(100);
        assertEquals(
                inversion, choosePair(0, List.of(deletionPastMegabase, inversion), 60, List.of(megabaseMate), 0).first().alignment());
    }

    @Test
    public void testPairScoreIgnoresUnsetScoreForFixedMate()
    {
        LiftedAlignment spliced = new LiftedAlignment(CHR_1, 150_704_335, "9M2209N142M", 0, false, true, null).withGenomicScore(151);
        LiftedAlignment clipped = new LiftedAlignment(CHR_1, 150_706_572, "28S123M", 0, false, true, null).withGenomicScore(123);
        LiftedAlignment mate = new LiftedAlignment(CHR_1, 150_704_161, "34M82N67M2209N50M", 0, false, true, null);

        PairSelection outcome = choosePair(0, List.of(spliced, clipped), 0, List.of(mate), 0);

        assertEquals(new PairSelection(new Selection(spliced, false), new Selection(mate, false)), outcome);
    }

    @Test
    public void testPairRandomTieOnlyMarksTheTiedMate()
    {
        LiftedAlignment upstream = new LiftedAlignment(CHR_1, 100_000, "52M", 0, false, true, null).withGenomicScore(100);
        LiftedAlignment downstream = new LiftedAlignment(CHR_1, 300_000, "52M", 0, false, true, null).withGenomicScore(100);
        LiftedAlignment mate = new LiftedAlignment(CHR_1, 200_000, "52M", 0, false, true, null).withGenomicScore(100);

        PairSelection outcome = choosePair(0, List.of(upstream, downstream), 0, List.of(mate), 0);

        assertTrue(outcome.first().randomTie());
        assertFalse(outcome.second().randomTie());
    }

    @Test
    public void testPositiveMapQualityPairKeepsBwaPlacements()
    {
        LiftedAlignment bwa = new LiftedAlignment(CHR_1, 100, "100M", 0, false, true, null);
        LiftedAlignment closerToMate = new LiftedAlignment(CHR_1, 1100, "100M", 0, false, true, null);
        LiftedAlignment mate = new LiftedAlignment(CHR_1, 1000, "100M", 0, false, false, null);

        assertEquals(bwa, choosePair(60, List.of(bwa, closerToMate), 60, List.of(mate), 0).first().alignment());
    }

    @Test
    public void testPairSelectionIsIndependentOfMateOrder()
    {
        LiftedAlignment firstChr1 = new LiftedAlignment(CHR_1, 100, "52M", 0, false, true, null).withGenomicScore(50);
        LiftedAlignment firstChr2 = new LiftedAlignment(CHR_2, 100, "52M", 0, false, true, null).withGenomicScore(100);
        LiftedAlignment secondChr1 = new LiftedAlignment(CHR_1, 250, "52M", 0, false, true, null).withGenomicScore(100);
        LiftedAlignment secondChr2 = new LiftedAlignment(CHR_2, 250, "52M", 0, false, true, null).withGenomicScore(50);

        PairSelection forward = choosePair(0, List.of(firstChr1, firstChr2), 0, List.of(secondChr1, secondChr2), 0);
        PairSelection reverse = choosePair(0, List.of(secondChr1, secondChr2), 0, List.of(firstChr1, firstChr2), 0);

        assertEquals(firstChr1, forward.first().alignment());
        assertEquals(secondChr1, forward.second().alignment());
        assertEquals(secondChr1, reverse.first().alignment());
        assertEquals(firstChr1, reverse.second().alignment());
    }

    @Test
    public void testMateDistanceExcludesIntronicCigarSpan()
    {
        LiftedAlignment spliced = new LiftedAlignment(CHR_1, 100, "10M1000N10M", 0, false, true, null);
        LiftedAlignment insideIntron = new LiftedAlignment(CHR_1, 500, "10M", 0, false, true, null);
        LiftedAlignment overlappingExon = new LiftedAlignment(CHR_1, 1115, "10M", 0, false, true, null);
        LiftedAlignment otherChromosome = new LiftedAlignment(CHR_2, 100, "10M", 0, false, true, null);

        assertEquals(391, spliced.alignedBlockDistance(insideIntron));
        assertEquals(0, spliced.alignedBlockDistance(overlappingExon));
        assertEquals(Integer.MAX_VALUE, spliced.alignedBlockDistance(otherChromosome));
    }

    @Test
    public void testCountDistinctLoci()
    {
        LiftedAlignment spliced = new LiftedAlignment(CHR_1, 150, "50M100N50M", 0, true, true, FORWARD);
        assertEquals(1, countDistinctLoci(List.of(spliced), spliced));

        LiftedAlignment nested = new LiftedAlignment(CHR_1, 300, "50S50M", 0, true, true, FORWARD);
        assertEquals(1, countDistinctLoci(List.of(spliced, nested), spliced));

        LiftedAlignment otherChromosome = new LiftedAlignment(CHR_2, 5000, "100M", 0, false, true, null);
        assertEquals(2, countDistinctLoci(List.of(spliced, otherChromosome), spliced));

        LiftedAlignment first = new LiftedAlignment(CHR_1, 1000, "150M", 0, false, true, null);
        LiftedAlignment second = new LiftedAlignment(CHR_1, 2000, "150M", 0, false, true, null);
        LiftedAlignment third = new LiftedAlignment(CHR_1, 3000, "150M", 0, false, true, null);
        assertEquals(3, countDistinctLoci(List.of(first, second, third), first));

        LiftedAlignment chosen = new LiftedAlignment(CHR_1, 1000, "100M", 0, false, true, null);
        LiftedAlignment overlapping = new LiftedAlignment(CHR_1, 1080, "100M", 0, false, true, null);
        LiftedAlignment overlappingOnlyTheOverlapping = new LiftedAlignment(CHR_1, 1160, "100M", 0, false, true, null);
        assertEquals(2, countDistinctLoci(List.of(chosen, overlapping, overlappingOnlyTheOverlapping), chosen));
    }

    @Test
    public void testMapQualityOfChosenAlignment()
    {
        LiftedAlignment outsideExon = new LiftedAlignment(CHR_1, 3000, "100M", 0, false, true, null);
        LiftedRecord singleLocus = applySelection(0, false, new Selection(outsideExon, false), outsideExon);
        assertEquals(60, singleLocus.mapQuality());

        LiftedRecord graded = applySelection(37, false, new Selection(outsideExon, false), outsideExon);
        assertEquals(37, graded.mapQuality());

        LiftedRecord xsEqualsAs = applySelection(0, true, new Selection(outsideExon, false), outsideExon);
        assertEquals(0, xsEqualsAs.mapQuality());

        LiftedAlignment inExon = new LiftedAlignment(CHR_1, 1500, "100M", 0, false, true, null);
        LiftedRecord xsEqualsAsInExon = applySelection(0, true, new Selection(inExon, false), inExon);
        assertEquals(60, xsEqualsAsInExon.mapQuality());

        LiftedAlignment fromTranscript = new LiftedAlignment(CHR_1, 3000, "100M", 0, true, true, FORWARD);
        LiftedRecord xsEqualsAsFromTranscript = applySelection(0, true, new Selection(fromTranscript, false), fromTranscript);
        assertEquals(60, xsEqualsAsFromTranscript.mapQuality());

        LiftedAlignment otherLocus = new LiftedAlignment(CHR_2, 2000, "100M", 0, false, true, null);
        LiftedRecord multipleLoci = applySelection(0, false, new Selection(outsideExon, false), outsideExon, otherLocus);
        assertEquals(0, multipleLoci.mapQuality());

        LiftedAlignment overlapping = new LiftedAlignment(CHR_1, 3050, "100M", 0, false, true, null);
        LiftedRecord randomTie = applySelection(0, false, new Selection(outsideExon, true), outsideExon, overlapping);
        assertEquals(0, randomTie.mapQuality());

        LiftedAlignment clipped = new LiftedAlignment(CHR_1, 3000, "50M50S", 0, false, true, null);
        LiftedAlignment merged = clipped.withSupplementaryMerge(
                3000, "50M450N50M", List.of(1), List.of(new ChrBaseRegion(CHR_1, 3050, 3499)), 20, null);
        LiftedRecord mergeAtOneLocus = applySelection(0, true, new Selection(merged, false), clipped, merged);
        assertEquals(60, mergeAtOneLocus.mapQuality());

        LiftedRecord mergeWithOtherLocus = applySelection(0, true, new Selection(merged, false), clipped, otherLocus, merged);
        assertEquals(20, mergeWithOtherLocus.mapQuality());
    }

    @Test
    public void testMergesOfOtherPlacementsAreDropped()
    {
        LiftedAlignment clipped = new LiftedAlignment(CHR_1, 3000, "50M50S", 0, false, true, null);
        LiftedAlignment otherClipped = new LiftedAlignment(CHR_2, 2000, "50M50S", 0, false, true, null);
        LiftedAlignment merged = clipped.withSupplementaryMerge(
                3000, "50M450N50M", List.of(1), List.of(new ChrBaseRegion(CHR_1, 3050, 3499)), 60, null);
        LiftedAlignment otherMerged = otherClipped.withSupplementaryMerge(
                2000, "50M450N50M", List.of(1), List.of(new ChrBaseRegion(CHR_2, 2050, 2499)), 60, null);

        LiftedRecord lifted = applySelection(0, false, new Selection(merged, false), clipped, otherClipped, merged, otherMerged);

        assertEquals(List.of(clipped, otherClipped, merged), lifted.liftedAlignments());
        assertEquals(2, lifted.chosenIndex());
    }

    @Test
    public void testSupplementariesFollowTheChosenPlacement()
    {
        LiftedAlignment absorbed = new LiftedAlignment(CHR_1, 1501, "50S50M50S", 0, false, true, null);
        LiftedAlignment unmerged = new LiftedAlignment(CHR_2, 2000, "100S50M", 0, false, true, null);
        LiftedAlignment unmergedAlternate = new LiftedAlignment(CHR_2, 3000, "100S50M", 0, false, true, null);

        LiftedAlignment placement = new LiftedAlignment(CHR_1, 1001, "50M100S", 0, false, true, null)
                .withSupplementaryPicks(Map.of(1, new Selection(absorbed, false), 2, new Selection(unmergedAlternate, true)));
        LiftedAlignment merged = placement.withSupplementaryMerge(
                1001, "50M450N50M50S", List.of(1), List.of(new ChrBaseRegion(CHR_1, 1051, 1500)), 60, null);

        List<LiftedRecord> liftedRecords = new ArrayList<>(List.of(
                new LiftedRecord(record(placement, 0, false, false), 0, 0, List.of(placement, merged)),
                new LiftedRecord(record(absorbed, 60, false, true), 60, 0, List.of(absorbed)),
                new LiftedRecord(record(unmerged, 0, true, true), 0, 0, List.of(unmerged, unmergedAlternate))));
        mSelector.chooseAlignments(liftedRecords, new ArrayList<>());

        assertEquals(merged.withGenomicScore(100), liftedRecords.get(0).chosenAlignment());
        assertFalse(liftedRecords.get(1).hasPlacement());
        assertEquals(1, liftedRecords.get(2).chosenIndex());
    }

    private LiftedRecord applySelection(
            final int mapQuality, final boolean xsEqualsAs, final Selection selection, final LiftedAlignment... alignments)
    {
        SAMRecord record = record(alignments[0], mapQuality, xsEqualsAs, false);
        return mSelector.applySelection(new LiftedRecord(record, mapQuality, 0, List.of(alignments)), selection);
    }

    private static SAMRecord record(
            final LiftedAlignment alignment, final int mapQuality, final boolean xsEqualsAs, final boolean isSupplementary)
    {
        SAMRecord record = createSamRecordUnpaired(
                "READ_01", alignment.liftedPosition().Chromosome, alignment.liftedPosition().Position,
                "A".repeat(cigarFromStr(alignment.liftedCigar()).getReadLength()), alignment.liftedCigar(), !alignment.forwardStrand(),
                isSupplementary, null);
        record.setMappingQuality(mapQuality);
        record.setAttribute(ALIGNMENT_SCORE_ATTRIBUTE, 50);
        record.setAttribute(XS_ATTRIBUTE, xsEqualsAs ? 50 : 20);
        return record;
    }
}
