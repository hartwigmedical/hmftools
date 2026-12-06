package com.hartwig.hmftools.tars.liftback.select;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.EMPTY_REF_GENOME;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.TX_CONTIG;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.bases;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.exonRegionIndex;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.resolve;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.threeExonContig;
import static com.hartwig.hmftools.tars.liftback.select.AlignmentSelector.countDistinctLoci;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.List;

import com.hartwig.hmftools.common.genome.refgenome.RefGenomeInterface;
import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.tars.common.ContigEntry;
import com.hartwig.hmftools.tars.liftback.EnsemblAnnotationIndex;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.TarsTestFixtures;
import com.hartwig.hmftools.tars.liftback.TarsTestFixtures.TestGenome;
import com.hartwig.hmftools.tars.liftback.emit.BamRecordEmitter;
import com.hartwig.hmftools.tars.liftback.translate.LiftedRecordBuilder;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

public class AlignmentSelectorTest
{
    private static List<ContigEntry> contigMap()
    {
        return List.of(threeExonContig());
    }

    private static SAMRecord newRecord(final String contig, final int pos, final String cigar)
    {
        return TarsTestFixtures.mappedRecord("read", contig, pos, cigar);
    }

    @Test
    public void testSingleEndPrimaryLifted()
    {
        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, TarsTestFixtures.unpairedPrimaryRecord(TX_CONTIG, 51, "100M"), EMPTY_REF_GENOME);

        assertTrue(result.hasPlacement());
        assertEquals(CHR_1, result.finalChromosome());
        assertEquals(150, result.finalPos());
        assertEquals("50M100N50M", result.finalCigar());
    }

    @Test
    public void testSingleEndSupplementaryLifted()
    {
        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(
                liftedRecordBuilder, selector,
                TarsTestFixtures.unpairedSupplementaryRecord(TX_CONTIG, 51, "100M", TX_CONTIG + ",1,+,60M40S,60,0;"), EMPTY_REF_GENOME);

        assertTrue(result.hasPlacement());
        assertEquals(CHR_1, result.finalChromosome());
        assertEquals(150, result.finalPos());
    }

    @Test
    public void testUnmapped()
    {
        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, TarsTestFixtures.unmappedRecord("read"), EMPTY_REF_GENOME);

        assertFalse(result.hasPlacement());
        assertTrue(result.liftedAlignments().isEmpty());
    }

    @Test
    public void testRefOnlyExonic()
    {
        SAMRecord record = newRecord(CHR_1, 1000, "150M");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertEquals(CHR_1, result.finalChromosome());
        assertEquals(1000, result.finalPos());
        assertEquals("150M", result.finalCigar());
        assertFalse(result.hasNCigar());
        assertEquals(1, countDistinctLoci(result.liftedAlignments(), result.chosenAlignment()));
    }

    @Test
    public void testTxPrimaryUniqueWithinExon()
    {
        SAMRecord record = newRecord(TX_CONTIG, 1, "50M");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertEquals(CHR_1, result.finalChromosome());
        assertEquals(100, result.finalPos());
        assertEquals("50M", result.finalCigar());
        assertFalse(result.hasNCigar());
    }

    @Test
    public void testTxPrimaryUniqueJunctionCrosser()
    {
        SAMRecord record = newRecord(TX_CONTIG, 51, "100M");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertEquals(CHR_1, result.finalChromosome());
        assertEquals(150, result.finalPos());
        assertEquals("50M100N50M", result.finalCigar());
        assertTrue(result.hasNCigar());
    }

    @Test
    public void testRefTxAgree()
    {
        SAMRecord record = newRecord(CHR_1, 100, "50M");
        record.setAttribute("XA", TX_CONTIG + ",+1,50M,0;");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertEquals(1, countDistinctLoci(result.liftedAlignments(), result.chosenAlignment()));
    }

    @Test
    public void testIntronRetRefBetter()
    {
        SAMRecord record = newRecord(CHR_1, 170, "50M");
        record.setAttribute("XA", TX_CONTIG + ",+71,30M20S,0;");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertEquals(1, countDistinctLoci(result.liftedAlignments(), result.chosenAlignment()));
    }

    @Test
    public void testTxSoftClipNotAtBoundaryFallsToAmbiguous()
    {
        SAMRecord record = newRecord(CHR_1, 170, "50M");
        record.setAttribute("XA", TX_CONTIG + ",+71,25M25S,0;");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertEquals(1, countDistinctLoci(result.liftedAlignments(), result.chosenAlignment()));
    }

    @Test
    public void testMultiLocusTwoLoci()
    {
        SAMRecord record = newRecord(TX_CONTIG, 1, "50M");
        record.setAttribute("XA", "chr5,+5000,50M,0;");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertEquals(2, countDistinctLoci(result.liftedAlignments(), result.chosenAlignment()));
    }

    @Test
    public void testDistinctLocusAltBlocksMapQualityRescue()
    {
        SAMRecord record = newRecord(TX_CONTIG, 1, "50M");
        record.setMappingQuality(0);
        record.setAttribute("XA", "chr5,+5000,50M,3;");
        record.setReadBases(bases("A".repeat(50)));
        RefGenomeInterface ref = new TestGenome()
                .with(CHR_1, 200, 'A').with("chr5", 5100, 'A').set("chr5", 5000, "CCC")
                .asRefGenome();

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, ref);

        assertEquals(2, countDistinctLoci(result.liftedAlignments(), result.chosenAlignment()));
        assertEquals(0, result.mapQuality());
    }

    @Test
    public void testNestedSpanAltCountsAsSingleLocusAndBumpsMapQuality()
    {
        SAMRecord record = newRecord(TX_CONTIG, 51, "100M");
        record.setMappingQuality(0);
        record.setAttribute("XA", TX_CONTIG + ",+101,50S50M,0;");
        record.setReadBases(bases("A".repeat(100)));
        RefGenomeInterface ref = new TestGenome().with(CHR_1, 600, 'A').asRefGenome();

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, ref);

        assertEquals(1, countDistinctLoci(result.liftedAlignments(), result.chosenAlignment()));
        assertEquals(60, result.mapQuality());
    }

    @Test
    public void testChainedOverlapAltNotMergedThroughPrimary()
    {
        SAMRecord record = newRecord(CHR_1, 1000, "100M");
        record.setMappingQuality(0);
        record.setAttribute("XA", CHR_1 + ",+1080,100M,0;" + CHR_1 + ",+1160,100M,0;");
        record.setReadBases(bases("A".repeat(100)));
        RefGenomeInterface ref = new TestGenome()
                .with(CHR_1, 1300, 'A').set(CHR_1, 1150, "C").set(CHR_1, 1250, "C")
                .asRefGenome();

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, ref);

        assertEquals(2, countDistinctLoci(result.liftedAlignments(), result.chosenAlignment()));
        assertEquals(0, result.mapQuality());
    }

    @Test
    public void testRefOnlyMulti()
    {
        SAMRecord record = newRecord(CHR_1, 1000, "50M");
        record.setAttribute("XA", "chr5,+5000,50M,0;");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertEquals(2, countDistinctLoci(result.liftedAlignments(), result.chosenAlignment()));
    }

    @Test
    public void testTxPrimaryMulti()
    {
        ContigEntry entryB = new ContigEntry(
                new ChrBaseRegion("ensG_OTHER_T", 1, 100), "GO", "OTHER", "TO", "chr5", 1,
                List.of(new BaseRegion(2000, 2099)));
        List<ContigEntry> twoContigs = List.of(threeExonContig(), entryB);

        SAMRecord record = newRecord(TX_CONTIG, 1, "50M");
        record.setAttribute("XA", "ensG_OTHER_T,+1,50M,0;");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(twoContigs);
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(twoContigs));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertEquals(2, countDistinctLoci(result.liftedAlignments(), result.chosenAlignment()));
    }

    @Test
    public void testSupplementary()
    {
        SAMRecord record = newRecord(CHR_1, 1000, "60M40S");
        record.setSupplementaryAlignmentFlag(true);

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertTrue(result.hasPlacement());
    }

    @Test
    public void testSupplementaryOnTxContigGetsLifted()
    {
        SAMRecord record = newRecord(TX_CONTIG, 51, "100M");
        record.setSupplementaryAlignmentFlag(true);
        record.setMappingQuality(0);

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertTrue(result.hasPlacement());
        assertEquals(CHR_1, result.finalChromosome());
        assertEquals(150, result.finalPos());
        assertEquals("50M100N50M", result.finalCigar());
        assertTrue(result.hasNCigar());
        assertNull(BamRecordEmitter.xaTag(result));
        assertEquals(60, result.mapQuality());
    }

    @Test
    public void testSupplementaryXaAlignmentsAreLiftedAndDeduplicatedAgainstSelf()
    {
        SAMRecord record = newRecord(CHR_1, 300, "50S50M");
        record.setSupplementaryAlignmentFlag(true);
        record.setAttribute(
                "XA", CHR_1 + ",+300,50S50M,0;" + TX_CONTIG + ",+151,50S50M,0;");

        LiftedRecord result = resolve(
                new LiftedRecordBuilder(contigMap()), new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap())),
                record, EMPTY_REF_GENOME);

        assertEquals(2, result.liftedAlignments().size());
        assertEquals(CHR_1, result.liftedAlignments().get(1).liftedPosition().Chromosome);
        assertEquals(350, result.liftedAlignments().get(1).liftedPosition().Position);
        assertEquals("50S50M", result.liftedAlignments().get(1).liftedCigar());
        assertTrue(result.liftedAlignments().get(1).fromTxContig());
    }

    @Test
    public void testSupplementaryOnTxContigUnliftablePastEnd()
    {
        SAMRecord record = newRecord(TX_CONTIG, 251, "10M");
        record.setSupplementaryAlignmentFlag(true);

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertFalse(result.hasPlacement());
        assertTrue(result.liftedAlignments().isEmpty());
    }

    @Test
    public void testPrimaryUnliftablePastEnd()
    {
        SAMRecord record = newRecord(TX_CONTIG, 251, "10M");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertFalse(result.hasPlacement());
    }

    @Test
    public void testPrimaryTrailingOverhangClampedToSoftClip()
    {
        SAMRecord record = newRecord(TX_CONTIG, 200, "100M");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertTrue(result.finalCigar().endsWith("49S"));
    }

    @Test
    public void testIntronRetRefBetterLeadingSoftClipBoundary()
    {
        SAMRecord record = newRecord(CHR_1, 300, "30M");
        record.setAttribute("XA", TX_CONTIG + ",+101,20S30M,0;");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertEquals(1, countDistinctLoci(result.liftedAlignments(), result.chosenAlignment()));
    }

    @Test
    public void testXaDedupDropsDuplicateAlts()
    {
        SAMRecord record = newRecord(TX_CONTIG, 1, "50M");
        record.setAttribute("XA", "chr5,+5000,50M,0;chr5,+5000,50M,0;");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertEquals(2, result.liftedAlignments().size());
    }

    @Test
    public void testXaCopyFromTranscriptContigFoldsIntoPrimaryAlignment()
    {
        SAMRecord record = newRecord(CHR_1, 100, "50M");
        record.setAttribute("XA", TX_CONTIG + ",+1,50M,0;" + CHR_1 + ",+100,50M,0;");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertEquals(1, result.liftedAlignments().size());
        assertTrue(result.chosenAlignment().refAndTxAgree());
    }

    @Test
    public void testXaAtSamePositionWithOtherCigarIsNotACopy()
    {
        SAMRecord record = newRecord(CHR_1, 100, "50M");
        record.setAttribute("XA", TX_CONTIG + ",+1,45M5S,0;");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertEquals(2, result.liftedAlignments().size());
        assertFalse(result.liftedAlignments().get(0).refAndTxAgree());
    }

    @Test
    public void testCrossLocusBothSplicedRemainsMultiLocus()
    {
        SAMRecord record = newRecord(TX_CONTIG, 51, "100M");
        record.setAttribute("XA", "chr5,+5000,50M100N50M,0;");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        assertTrue(result.chosenAlignment().fromTxContig());
    }

    @Test
    public void testCountDistinctLociDedupesIdenticalLiftedXaEntries()
    {
        SAMRecord primary = newRecord(TX_CONTIG, 51, "100M");
        primary.setAttribute(
                "XA",
                TX_CONTIG + ",+51,100M,0;"
                        + TX_CONTIG + ",+51,100M,0;"
                        + TX_CONTIG + ",+51,100M,0;"
                        + TX_CONTIG + ",+51,100M,0;");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, primary, EMPTY_REF_GENOME);

        assertEquals(CHR_1, result.finalChromosome());
        assertEquals(150, result.finalPos());
        assertEquals("50M100N50M", result.finalCigar());
        assertEquals(1, countDistinctLoci(result.liftedAlignments(), result.chosenAlignment()));
    }

    @Test
    public void testCountDistinctLociCountsDistinctLiftedLoci()
    {
        SAMRecord primary = newRecord(CHR_1, 1000, "150M");
        primary.setAttribute(
                "XA",
                CHR_1 + ",+2000,150M,0;"
                        + CHR_1 + ",+3000,150M,0;");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, primary, EMPTY_REF_GENOME);

        assertEquals(3, countDistinctLoci(result.liftedAlignments(), result.chosenAlignment()));
    }

    @Test
    public void testHiddenTieRefOnlyOutsideIndexedExonHoldsAtZero() throws Exception
    {
        SAMRecord record = newRecord(CHR_1, 1500, "150M");
        record.setMappingQuality(0);
        record.setAttribute("AS", 151);
        record.setAttribute("XS", 151);

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector sidecarIndex = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        assertEquals(0, resolve(liftedRecordBuilder, sidecarIndex, record, EMPTY_REF_GENOME).mapQuality());

        EnsemblAnnotationIndex annotationIndex = exonRegionIndex(CHR_1, List.of(new int[] { 1400, 1700 }));
        AlignmentSelector withIndex = new AlignmentSelector(annotationIndex);
        LiftedRecord result = resolve(liftedRecordBuilder, withIndex, record, EMPTY_REF_GENOME);
        assertEquals(0, result.mapQuality());
    }

    @Test
    public void testHiddenTieOutsideExonKeepsMapQualityZero() throws Exception
    {
        SAMRecord record = newRecord(CHR_1, 5000, "150M");
        record.setMappingQuality(0);
        record.setAttribute("AS", 151);
        record.setAttribute("XS", 151);

        EnsemblAnnotationIndex annotationIndex = exonRegionIndex(
                CHR_1, List.of(new int[] { 1400, 1700 }));
        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(annotationIndex);
        assertEquals(0, resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME).mapQuality());
    }

    @Test
    public void testMapQualityPolicy()
    {
        List<MapQualityCase> cases = List.of(
                new MapQualityCase("single locus", 0, 1, false, false, false, false, 60),
                new MapQualityCase("hidden tie", 0, 1, true, false, false, false, 0),
                new MapQualityCase("hidden tie on tx", 0, 1, true, true, false, false, 60),
                new MapQualityCase("hidden tie in exon", 0, 1, true, false, true, false, 60),
                new MapQualityCase("MAPQ 60", 60, 1, false, false, false, false, 60),
                new MapQualityCase("graded MAPQ", 37, 1, false, false, false, false, 37),
                new MapQualityCase("multiple loci", 0, 2, false, false, false, false, 0),
                new MapQualityCase("random tie", 0, 1, false, false, false, true, 0));

        for(MapQualityCase test : cases)
        {
            assertEquals(
                    test.name(), test.expected(), AlignmentSelector.updatedMapQuality(
                            test.input(), test.loci(), test.xsEqualsAs(), test.fromTx(), test.inExon(), test.randomTie()));
        }
    }

    private record MapQualityCase(
            String name, int input, int loci, boolean xsEqualsAs, boolean fromTx,
            boolean inExon, boolean randomTie, int expected)
    {
    }

    @Test
    public void testOppositeStrandXaAltsNotCollapsed()
    {
        SAMRecord record = newRecord(CHR_1, 1000, "50M");
        record.setAttribute("XA", "chr5,+5000,50M,0;chr5,-5000,50M,0;");

        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));
        LiftedRecord result = resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME);

        String xa = BamRecordEmitter.xaTag(result);
        assertNotNull(xa);
        assertTrue("both strands kept: " + xa, xa.contains("chr5,+5000") && xa.contains("chr5,-5000"));
    }

    private static final String CHR1 = "chr1";
    private static final String CHR2 = "chr2";

    private static final String TX_JUNCTION_CIGAR = "50M100N50M";
    private static final String FULL_MATCH_CIGAR = "100M";
    private static final String SOFTCLIP_CIGAR = "50M51S";

    private static LiftedAlignment tx(
            final String chrom, final int pos, final String cigar, final int numMismatches)
    {
        return new LiftedAlignment(chrom, pos, cigar, numMismatches, true, true, Orientation.FORWARD);
    }

    private static LiftedAlignment ref(final String chrom, final int pos, final String cigar)
    {
        return new LiftedAlignment(chrom, pos, cigar, 0, false, true, null);
    }

    private static LiftedAlignment refReverse(final String chrom, final int pos, final String cigar)
    {
        return new LiftedAlignment(chrom, pos, cigar, 0, false, false, null);
    }

    private static List<LiftedAlignment> set(final LiftedAlignment... alignments)
    {
        List<LiftedAlignment> list = new ArrayList<>();
        for(LiftedAlignment alignment : alignments)
        {
            list.add(alignment);
        }
        return list;
    }

    private static boolean refAndTxAgreeOf(final LiftedAlignment... alignments)
    {
        return AlignmentSelector.refAndTxAgree(set(alignments));
    }

    @Test
    public void testRefAndTxAgree()
    {
        LiftedAlignment agreeing = ref(CHR1, 100, FULL_MATCH_CIGAR).withRefAndTxAgree();

        assertTrue(refAndTxAgreeOf(agreeing));
        assertFalse(refAndTxAgreeOf(ref(CHR1, 100, FULL_MATCH_CIGAR)));
        assertFalse(refAndTxAgreeOf(agreeing, tx(CHR2, 200, FULL_MATCH_CIGAR, 0)));
    }

    private static List<LiftedAlignment> contestedSet()
    {
        LiftedAlignment self = ref(CHR1, 100, "50M51S");
        LiftedAlignment txAlt = tx(CHR1, 100, "100M", 0);
        return set(self, txAlt);
    }

    private static List<LiftedAlignment> multiLocusSet()
    {
        LiftedAlignment self = ref(CHR1, 100, "151M");
        LiftedAlignment altB = tx(CHR2, 200, "151M", 0);
        return set(self, altB);
    }

    @Test
    public void testBwaPriorityKeepsSelf()
    {
        List<LiftedAlignment> alignments = contestedSet();
        alignments.set(0, alignments.get(0).withGenomicScore(10));
        alignments.set(1, alignments.get(1).withGenomicScore(99));
        AlignmentSelector.Selection outcome = AlignmentSelector.choose(60, alignments, 0);
        assertSame(alignments.get(0), outcome.alignment());
        assertFalse(outcome.randomTie());
    }

    @Test
    public void testDecisiveScoreWinsRegardlessOfSeed()
    {
        List<LiftedAlignment> refWins = contestedSet();
        refWins.set(0, refWins.get(0).withGenomicScore(90));
        refWins.set(1, refWins.get(1).withGenomicScore(50));
        AlignmentSelector.Selection refResult = AlignmentSelector.choose(0, refWins, 1);
        assertSame(refWins.get(0), refResult.alignment());
        assertFalse(refResult.randomTie());

        List<LiftedAlignment> txWins = contestedSet();
        txWins.set(0, txWins.get(0).withGenomicScore(40));
        txWins.set(1, txWins.get(1).withGenomicScore(88));
        AlignmentSelector.Selection txResult = AlignmentSelector.choose(0, txWins, 0);
        assertSame(txWins.get(1), txResult.alignment());
        assertFalse(txResult.randomTie());
    }

    @Test
    public void testScoreTieFallsToSeededRandom()
    {
        List<LiftedAlignment> even = contestedSet();
        even.set(0, even.get(0).withGenomicScore(70));
        even.set(1, even.get(1).withGenomicScore(70));
        AlignmentSelector.Selection evenResult = AlignmentSelector.choose(0, even, 0);
        assertSame(even.get(0), evenResult.alignment());
        assertTrue(evenResult.randomTie());

        List<LiftedAlignment> odd = contestedSet();
        odd.set(0, odd.get(0).withGenomicScore(70));
        odd.set(1, odd.get(1).withGenomicScore(70));
        AlignmentSelector.Selection oddResult = AlignmentSelector.choose(0, odd, 1);
        assertSame(odd.get(1), oddResult.alignment());
        assertTrue(oddResult.randomTie());
    }

    @Test
    public void testScoreTieJunctionBeatsSoftClipAtSameLocus()
    {
        LiftedAlignment softClip = ref(CHR1, 100, SOFTCLIP_CIGAR).withGenomicScore(80);
        LiftedAlignment junction = tx(CHR1, 100, TX_JUNCTION_CIGAR, 0).withGenomicScore(80);
        List<LiftedAlignment> alignments = set(softClip, junction);
        AlignmentSelector.Selection outcome = AlignmentSelector.choose(0, alignments, 0);
        assertSame(junction, outcome.alignment());
        assertFalse(outcome.randomTie());
    }

    @Test
    public void testScoreTieJunctionAtDifferentLocusStaysRandom()
    {
        LiftedAlignment softClip = ref(CHR1, 100, SOFTCLIP_CIGAR).withGenomicScore(80);
        LiftedAlignment junction = tx(CHR2, 200, TX_JUNCTION_CIGAR, 0).withGenomicScore(80);
        List<LiftedAlignment> alignments = set(softClip, junction);
        AlignmentSelector.Selection outcome = AlignmentSelector.choose(0, alignments, 0);
        assertSame("seed 0 -> first placement", softClip, outcome.alignment());
        assertTrue(outcome.randomTie());
    }

    @Test
    public void testMultiLocusDecisiveScorePicksBestLocus()
    {
        List<LiftedAlignment> alignments = multiLocusSet();
        alignments.set(0, alignments.get(0).withGenomicScore(60));
        alignments.set(1, alignments.get(1).withGenomicScore(130));
        AlignmentSelector.Selection outcome = AlignmentSelector.choose(0, alignments, 0);
        assertSame(alignments.get(1), outcome.alignment());
        assertFalse(outcome.randomTie());
    }

    @Test
    public void testMultiLocusScoreTieSeededRandom()
    {
        List<LiftedAlignment> alignments = multiLocusSet();
        alignments.set(0, alignments.get(0).withGenomicScore(100));
        alignments.set(1, alignments.get(1).withGenomicScore(100));
        AlignmentSelector.Selection outcome = AlignmentSelector.choose(0, alignments, 1);
        assertSame("seed 1 -> second placement", alignments.get(1), outcome.alignment());
        assertTrue(outcome.randomTie());
    }

    @Test
    public void testScoreTieCollapsesIdenticalPlacements()
    {
        LiftedAlignment self = ref(CHR1, 100, "100M").withGenomicScore(100);
        LiftedAlignment txSame = tx(CHR1, 100, "100M", 0).withGenomicScore(100);
        LiftedAlignment txSpliced = tx(CHR1, 100, TX_JUNCTION_CIGAR, 0).withGenomicScore(100);
        List<LiftedAlignment> alignments = set(self, txSame, txSpliced);
        AlignmentSelector.Selection outcome = AlignmentSelector.choose(0, alignments, 1);
        assertSame(txSpliced, outcome.alignment());
        assertTrue(outcome.randomTie());
    }

    @Test
    public void testPairProximityPrecedesCombinedAlignmentScore()
    {
        LiftedAlignment close = ref(CHR1, 100, "52M").withGenomicScore(50);
        LiftedAlignment distant = ref(CHR1, 500_000, "52M").withGenomicScore(100);

        LiftedAlignment mate = ref(CHR1, 250, "52M").withGenomicScore(100);

        AlignmentSelector.PairSelection outcome = AlignmentSelector.choosePair(
                0, set(close, distant),
                0, set(mate), 0);

        assertSame(close, outcome.first().alignment());
        assertSame(mate, outcome.second().alignment());
        assertFalse(outcome.first().randomTie());
    }

    @Test
    public void testPairScoreIgnoresUnsetScoreForFixedMate()
    {
        LiftedAlignment spliced = ref(CHR1, 150_704_335, "9M2209N142M").withGenomicScore(151);
        LiftedAlignment clipped = ref(CHR1, 150_706_572, "28S123M").withGenomicScore(123);
        LiftedAlignment mate = ref(CHR1, 150_704_161, "34M82N67M2209N50M");

        AlignmentSelector.PairSelection outcome = AlignmentSelector.choosePair(
                0, set(spliced, clipped),
                0, set(mate), 0);

        assertSame(spliced, outcome.first().alignment());
        assertSame(mate, outcome.second().alignment());
        assertFalse(outcome.first().randomTie());
    }

    @Test
    public void testPairRandomTieOnlyMarksTheTiedMate()
    {
        LiftedAlignment upstream = ref(CHR1, 100_000, "52M").withGenomicScore(100);
        LiftedAlignment downstream = ref(CHR1, 300_000, "52M").withGenomicScore(100);
        LiftedAlignment mate = ref(CHR1, 200_000, "52M").withGenomicScore(100);

        AlignmentSelector.PairSelection outcome = AlignmentSelector.choosePair(
                0, set(upstream, downstream),
                0, set(mate), 0);

        assertTrue(outcome.first().randomTie());
        assertFalse(outcome.second().randomTie());
    }

    @Test
    public void testPairSelectionPrefersDeletionBeforeShorterDuplication()
    {
        LiftedAlignment deletion = ref(CHR1, 100, "100M").withGenomicScore(100);
        LiftedAlignment duplication = ref(CHR1, 12_000, "100M").withGenomicScore(100);
        LiftedAlignment mate = refReverse(CHR1, 10_000, "100M");

        AlignmentSelector.PairSelection outcome = AlignmentSelector.choosePair(
                0, set(deletion, duplication),
                60, set(mate), 0);

        assertSame(deletion, outcome.first().alignment());
    }

    @Test
    public void testLocalPairingPrecedesSvShapedAlternative()
    {
        LiftedAlignment localPlacement = ref(CHR1, 100_000, "100M").withGenomicScore(100);
        LiftedAlignment deletion = ref(CHR1, 100, "100M").withGenomicScore(100);
        LiftedAlignment mate = refReverse(CHR1, 100_050, "100M");

        AlignmentSelector.PairSelection outcome = AlignmentSelector.choosePair(
                0, set(deletion, localPlacement),
                60, set(mate), 0);

        assertSame(localPlacement, outcome.first().alignment());
    }

    @Test
    public void testPairSvPreferenceStopsPastOneMegabase()
    {
        LiftedAlignment distantDeletion = ref(CHR1, 100, "100M").withGenomicScore(100);
        LiftedAlignment localInversion = refReverse(CHR1, 1_999_000, "100M").withGenomicScore(100);
        LiftedAlignment mate = refReverse(CHR1, 2_000_000, "100M");

        AlignmentSelector.PairSelection outcome = AlignmentSelector.choosePair(
                0, set(distantDeletion, localInversion),
                60, set(mate), 0);

        assertSame(localInversion, outcome.first().alignment());
    }

    @Test
    public void testPairSvPreferenceIncludesOneMegabaseBoundary()
    {
        LiftedAlignment boundaryDeletion = ref(CHR1, 100, "100M").withGenomicScore(100);
        LiftedAlignment localInversion = refReverse(CHR1, 998_000, "100M").withGenomicScore(100);
        LiftedAlignment mate = refReverse(CHR1, 1_000_199, "100M");

        AlignmentSelector.PairSelection outcome = AlignmentSelector.choosePair(
                0, set(localInversion, boundaryDeletion),
                60, set(mate), 0);

        assertSame(boundaryDeletion, outcome.first().alignment());
    }

    @Test
    public void testPositiveMapQualityPairKeepsBwaPlacements()
    {
        LiftedAlignment bwa = ref(CHR1, 1100, "100M");
        LiftedAlignment alternative = ref(CHR1, 100, "100M");
        LiftedAlignment mate = refReverse(CHR1, 1000, "100M");

        AlignmentSelector.PairSelection outcome = AlignmentSelector.choosePair(
                60, set(bwa, alternative),
                60, set(mate), 0);

        assertSame(bwa, outcome.first().alignment());
    }

    @Test
    public void testPairSelectionIsIndependentOfMateOrder()
    {
        LiftedAlignment firstChr1 = ref(CHR1, 100, "52M").withGenomicScore(50);
        LiftedAlignment firstChr2 = ref(CHR2, 100, "52M").withGenomicScore(100);
        LiftedAlignment secondChr1 = ref(CHR1, 250, "52M").withGenomicScore(100);
        LiftedAlignment secondChr2 = ref(CHR2, 250, "52M").withGenomicScore(50);

        AlignmentSelector.PairSelection forward = AlignmentSelector.choosePair(
                0, set(firstChr1, firstChr2),
                0, set(secondChr1, secondChr2), 0);
        AlignmentSelector.PairSelection reverse = AlignmentSelector.choosePair(
                0, set(secondChr1, secondChr2),
                0, set(firstChr1, firstChr2), 0);

        assertSame(firstChr1, forward.first().alignment());
        assertSame(secondChr1, forward.second().alignment());
        assertSame(secondChr1, reverse.first().alignment());
        assertSame(firstChr1, reverse.second().alignment());
    }

    @Test
    public void testMateDistanceExcludesIntronicCigarSpan()
    {
        LiftedAlignment spliced = ref(CHR1, 100, "10M1000N10M");
        LiftedAlignment insideIntron = ref(CHR1, 500, "10M");
        LiftedAlignment overlappingExon = ref(CHR1, 1115, "10M");

        assertEquals(391, spliced.alignedBlockDistance(insideIntron));
        assertEquals(0, spliced.alignedBlockDistance(overlappingExon));
        assertEquals(Integer.MAX_VALUE, spliced.alignedBlockDistance(ref(CHR2, 100, "10M")));
    }

    @Test
    public void testRecordWithoutNmTagIsRejected()
    {
        SAMRecord record = newRecord(TX_CONTIG, 1, "50M");
        record.setAttribute("NM", null);
        LiftedRecordBuilder liftedRecordBuilder = new LiftedRecordBuilder(contigMap());
        AlignmentSelector selector = new AlignmentSelector(EnsemblAnnotationIndex.fromContigEntries(contigMap()));

        assertThrows(IllegalStateException.class, () -> resolve(liftedRecordBuilder, selector, record, EMPTY_REF_GENOME));
    }
}
