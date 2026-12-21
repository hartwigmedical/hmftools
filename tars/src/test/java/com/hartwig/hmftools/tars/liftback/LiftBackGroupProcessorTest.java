package com.hartwig.hmftools.tars.liftback;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_CHROMOSOME_NAME;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.SUPPLEMENTARY_ATTRIBUTE;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.TX_CONTIG;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.alignmentSelector;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.assertValidCigar;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.bases;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.junctionIndex;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.overhangGate;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.pairedRecord;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.pairedUnmappedRecord;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.primaryRecord;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.refGenome;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.secondMateRecord;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.supplementaryMerger;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.supplementaryRecord;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.threeExonContig;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.unpairedPrimaryRecord;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.unpairedSupplementaryRecord;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;

import com.hartwig.hmftools.common.genome.refgenome.RefGenomeInterface;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.tars.liftback.TarsTestFixtures.TestGenome;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryMerger;
import com.hartwig.hmftools.tars.liftback.translate.AlignmentLifter;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

// A record that stays supplementary must carry an SA tag, since REDUX dedup reads the primary's coords from it: a supp whose
// SA entries all fail to lift is dropped rather than emitted with a null SA.
public class LiftBackGroupProcessorTest
{
    private static final String REF_BASES = "A".repeat(10_000);

    private static LiftBackGroupProcessor processor(
            final SupplementaryMerger supplementaryMerger, final RefGenomeInterface refGenome,
            final ExcludedRegions excludedRegions)
    {
        return new LiftBackGroupProcessor(
                new AlignmentLifter(List.of(threeExonContig())),
                alignmentSelector(EnsemblAnnotationIndex.fromContigEntries(List.of(threeExonContig())), refGenome),
                supplementaryMerger, overhangGate(refGenome), new GenomicAlignmentScorer(refGenome), excludedRegions);
    }

    private static List<SAMRecord> process(
            final List<SAMRecord> group, final SupplementaryMerger supplementaryMerger,
            final RefGenomeInterface refGenome, final ExcludedRegions excludedRegions)
    {
        List<SAMRecord> emitted = new ArrayList<>();
        processor(supplementaryMerger, refGenome, excludedRegions).processNameGroup(group, emitted::add);

        for(SAMRecord record : emitted)
        {
            assertValidCigar(record);
        }
        return emitted;
    }

    private static List<SAMRecord> process(final List<SAMRecord> group)
    {
        return process(group, noopSupplementary(), refGenome(CHR_1, REF_BASES), null);
    }

    private static ExcludedRegions excludedRegion(final String chromosome, final int start, final int end)
    {
        return new ExcludedRegions(Map.of(chromosome, List.of(new BaseRegion(start, end))));
    }

    // a non-null merger activates the AS-unmap gate, but with no annotated junctions it cannot improve any primary
    private static SupplementaryMerger noopSupplementary()
    {
        return supplementaryMerger(junctionIndex(Collections.emptySet()), refGenome(CHR_1, REF_BASES));
    }

    @Test
    public void testPrimaryLiftingIntoExcludedRegionIsUnmapped()
    {
        // the tx primary lifts to chr1:100, inside the excluded region; REDUX-style unmapping keeps the record but clears the cigar
        SAMRecord primary = unpairedPrimaryRecord(TX_CONTIG, 1, "50M");

        List<SAMRecord> emitted = process(
                List.of(primary), noopSupplementary(), refGenome(CHR_1, REF_BASES), excludedRegion(CHR_1, 50, 300));

        assertEquals(1, emitted.size());
        assertTrue(emitted.get(0).getReadUnmappedFlag());
        assertEquals(SAMRecord.NO_ALIGNMENT_CIGAR, emitted.get(0).getCigarString());
    }

    @Test
    public void testStatsCountInputsAndUnmapReasonsAcrossGroups()
    {
        LiftBackGroupProcessor processor = processor(noopSupplementary(), refGenome(CHR_1, REF_BASES), excludedRegion(CHR_1, 50, 300));

        // both mates lift to chr1:100, inside the excluded region
        processor.processNameGroup(
                List.of(primaryRecord(TX_CONTIG, 1, "50M"), secondMateRecord(TX_CONTIG, 1, "50M")), record ->
                {
                });
        processor.processNameGroup(
                List.of(unpairedPrimaryRecord(TX_CONTIG, 1, "50M")), record ->
                {
                });

        LiftBackStats stats = processor.stats();
        assertEquals(3, stats.RecordsSeen);
        assertEquals(3, stats.MappedPrimaries);
        assertEquals(3, stats.UnmappedExcludedRegion);

        // a deliberate unmap is not a lift failure
        assertEquals(0, stats.LiftFailed);
    }

    @Test
    public void testStatsSumAcrossWorkers()
    {
        LiftBackGroupProcessor first = processor(noopSupplementary(), refGenome(CHR_1, REF_BASES), excludedRegion(CHR_1, 50, 300));
        LiftBackGroupProcessor second = processor(noopSupplementary(), refGenome(CHR_1, REF_BASES), excludedRegion(CHR_1, 50, 300));
        first.processNameGroup(
                List.of(unpairedPrimaryRecord(TX_CONTIG, 1, "50M")), record ->
                {
                });
        second.processNameGroup(
                List.of(unpairedPrimaryRecord(TX_CONTIG, 1, "50M")), record ->
                {
                });

        LiftBackStats totals = new LiftBackStats();
        totals.add(first.stats());
        totals.add(second.stats());

        assertEquals(2, totals.RecordsSeen);
        assertEquals(2, totals.MappedPrimaries);
        assertEquals(2, totals.UnmappedExcludedRegion);
    }

    @Test
    public void testRecomputesNmAgainstGenomicRefAndDropsMd()
    {
        // the genomic ref stub is all 'A' and the read ends in two mismatches, so NM must be recomputed to 2 rather than carried
        // from the stale tx-contig NM:0, and MD must be dropped
        SAMRecord primary = unpairedPrimaryRecord(TX_CONTIG, 1, "50M");
        primary.setReadBases(bases("A".repeat(48) + "CC"));
        primary.setAttribute("NM", 0);
        primary.setAttribute("MD", "50");

        List<SAMRecord> emitted = process(List.of(primary), noopSupplementary(), refGenome(CHR_1, "A".repeat(600)), null);

        assertEquals(1, emitted.size());
        SAMRecord out = emitted.get(0);
        assertEquals(CHR_1, out.getReferenceName());
        assertEquals(Integer.valueOf(2), out.getIntegerAttribute("NM"));
        assertNull(out.getStringAttribute("MD"));
    }

    @Test
    public void testOverCapGenomicPrimaryMapQuality0NoXaUnmapped()
    {
        // bwa emits MAPQ 0 and no XA when a read maps past the -h 75 XA cap, so this genomic primary is unmapped even though the
        // placement selection sees a single locus and would otherwise bump it to 60
        SAMRecord primary = unpairedPrimaryRecord(CHR_1, 100, "50M");
        primary.setMappingQuality(0);

        List<SAMRecord> emitted = process(List.of(primary));

        assertEquals(1, emitted.size());
        assertTrue(emitted.get(0).getReadUnmappedFlag());
    }

    @Test
    public void testPairedMatesPatchedAgainstPerGroupPair()
    {
        // /1 lifts to chr1:100 and /2 (exon2) to chr1:300; the per-group pair must point each mate's fields at the other's lifted
        // coords without a whole-sample first pass
        SAMRecord mate1 = primaryRecord(TX_CONTIG, 1, "50M");
        SAMRecord mate2 = secondMateRecord(TX_CONTIG, 101, "50M");

        List<SAMRecord> emitted = process(List.of(mate1, mate2));

        assertEquals(2, emitted.size());
        SAMRecord out1 = emitted.stream().filter(SAMRecord::getFirstOfPairFlag).findFirst().orElseThrow();
        SAMRecord out2 = emitted.stream().filter(record -> !record.getFirstOfPairFlag()).findFirst().orElseThrow();

        assertEquals(CHR_1, out1.getReferenceName());
        assertEquals(100, out1.getAlignmentStart());
        assertEquals(CHR_1, out2.getReferenceName());
        assertEquals(300, out2.getAlignmentStart());

        assertEquals(CHR_1, out1.getMateReferenceName());
        assertEquals(300, out1.getMateAlignmentStart());
        assertEquals(CHR_1, out2.getMateReferenceName());
        assertEquals(100, out2.getMateAlignmentStart());
    }

    @Test
    public void testOneUnmappedMateIsPlacedBesideMappedMateReduxStyle()
    {
        // /1 is unmapped by the genomic over-cap rule while /2 stays mapped. REDUX parks the unmapped mate at /2's genomic
        // coordinate, and /2 points its unmapped-mate fields back at itself.
        SAMRecord mate1 = primaryRecord(CHR_1, 100, "50M");
        mate1.setMappingQuality(0);
        SAMRecord mate2 = secondMateRecord(CHR_1, 600, "50M");

        List<SAMRecord> emitted = process(List.of(mate1, mate2));

        assertEquals(2, emitted.size());
        SAMRecord out1 = emitted.stream().filter(SAMRecord::getFirstOfPairFlag).findFirst().orElseThrow();
        SAMRecord out2 = emitted.stream().filter(record -> !record.getFirstOfPairFlag()).findFirst().orElseThrow();

        assertTrue(out1.getReadUnmappedFlag());
        assertEquals(SAMRecord.NO_ALIGNMENT_CIGAR, out1.getCigarString());
        assertEquals(0, out1.getMappingQuality());
        assertEquals("1:100", out1.getStringAttribute("UM"));
        assertEquals(out2.getReferenceName(), out1.getReferenceName());
        assertEquals(out2.getAlignmentStart(), out1.getAlignmentStart());
        assertFalse(out1.getMateUnmappedFlag());
        assertEquals(out2.getReferenceName(), out1.getMateReferenceName());
        assertEquals(out2.getAlignmentStart(), out1.getMateAlignmentStart());

        assertFalse(out2.getReadUnmappedFlag());
        assertTrue(out2.getMateUnmappedFlag());
        assertEquals(out2.getReferenceName(), out2.getMateReferenceName());
        assertEquals(out2.getAlignmentStart(), out2.getMateAlignmentStart());
        assertFalse(out1.getProperPairFlag());
        assertFalse(out2.getProperPairFlag());
        assertEquals(0, out1.getInferredInsertSize());
        assertEquals(0, out2.getInferredInsertSize());
    }

    @Test
    public void testSingleEndPrimaryLiftedWithoutMatePatching()
    {
        // Ultima single-end: an unpaired primary lifts with no mate patching, and getFirstOfPairFlag() throws on unpaired records
        SAMRecord primary = unpairedPrimaryRecord(TX_CONTIG, 1, "50M");

        List<SAMRecord> emitted = process(List.of(primary));

        assertEquals(1, emitted.size());
        SAMRecord out = emitted.get(0);
        assertFalse(out.getReadPairedFlag());
        assertFalse(out.getReadUnmappedFlag());
        assertEquals(CHR_1, out.getReferenceName());
        assertEquals(100, out.getAlignmentStart());
        assertEquals(SAMRecord.NO_ALIGNMENT_REFERENCE_NAME, out.getMateReferenceName());
        assertEquals(0, out.getInferredInsertSize());
    }

    @Test
    public void testSplicedPrimaryStartingWithInsertionIsLifted()
    {
        SAMRecord primary = unpairedPrimaryRecord(TX_CONTIG, 81, "1I40M");

        List<SAMRecord> emitted = process(List.of(primary));

        assertEquals(1, emitted.size());
        SAMRecord out = emitted.get(0);
        assertEquals(CHR_1, out.getReferenceName());
        assertEquals(180, out.getAlignmentStart());
        assertEquals("1I20M100N20M", out.getCigarString());
    }

    @Test
    public void testSingleEndPrimaryWithSupplementaryLifted()
    {
        // exercises the mate refresh with a supp in the group, which is where the unpaired getFirstOfPairFlag() call sat
        SAMRecord primary = unpairedPrimaryRecord(TX_CONTIG, 100, "50M");
        SAMRecord supp = unpairedSupplementaryRecord(TX_CONTIG, 110, "30M", TX_CONTIG + ",100,+,50M,0,0;");

        List<SAMRecord> emitted = process(List.of(primary, supp));

        assertEquals(2, emitted.size());
        assertTrue(emitted.stream().noneMatch(SAMRecord::getReadPairedFlag));
        assertEquals(1, emitted.stream().filter(SAMRecord::getSupplementaryAlignmentFlag).count());
    }

    @Test
    public void testDuplicateSupplementariesCollapsed()
    {
        // bwa can emit the same junction on multiple tx contigs, so supps lifting to identical coords and strand collapse to one
        SAMRecord primary = unpairedPrimaryRecord(TX_CONTIG, 1, "50M");
        SAMRecord supp1 = unpairedSupplementaryRecord(TX_CONTIG, 110, "30M", TX_CONTIG + ",1,+,50M,0,0;");
        SAMRecord supp2 = unpairedSupplementaryRecord(TX_CONTIG, 110, "30M", TX_CONTIG + ",1,+,50M,0,0;");

        List<SAMRecord> emitted = process(List.of(primary, supp1, supp2));

        assertEquals(2, emitted.size());
        assertEquals(1, emitted.stream().filter(SAMRecord::getSupplementaryAlignmentFlag).count());
    }

    @Test
    public void testSupplementaryWhoseOwnPlacementCannotBeLiftedIsDropped()
    {
        SAMRecord primary = unpairedPrimaryRecord(TX_CONTIG, 1, "50M");
        SAMRecord supplementary = unpairedSupplementaryRecord(
                TX_CONTIG, 251, "10M", TX_CONTIG + ",1,+,50M,60,0;");

        List<SAMRecord> emitted = process(List.of(primary, supplementary));

        assertEquals(1, emitted.size());
        assertFalse(emitted.get(0).getSupplementaryAlignmentFlag());
        assertNull(emitted.get(0).getAttribute(SUPPLEMENTARY_ATTRIBUTE));
    }

    @Test
    public void testSupplementaryWithLiftableSaIsKept()
    {
        // same shape as the orphan case, but the SA entry lifts, so the supp is emitted with a rewritten genomic SA
        SAMRecord primary = unpairedPrimaryRecord(TX_CONTIG, 100, "50M");
        SAMRecord supp = unpairedSupplementaryRecord(TX_CONTIG, 110, "30M", TX_CONTIG + ",100,+,50M,0,0;");
        supp.setMappingQuality(0);

        List<SAMRecord> emitted = process(List.of(primary, supp));

        assertEquals(2, emitted.size());

        SAMRecord emittedSupp = emitted.stream().filter(SAMRecord::getSupplementaryAlignmentFlag).findFirst().orElse(null);
        assertNotNull(emittedSupp);
        String rewrittenSa = emittedSupp.getStringAttribute(SUPPLEMENTARY_ATTRIBUTE);
        assertNotNull(rewrittenSa);
        assertTrue(rewrittenSa.startsWith(CHR_1 + ","));
        assertNull(emittedSupp.getAttribute("XA"));
        assertEquals(60, emittedSupp.getMappingQuality());
    }

    @Test
    public void testLowAsPrimaryUnmappedWhenLiftbackDidNotImprove()
    {
        // the primary lifts but scores below the AS floor of 30, and supplementary merge with no junctions cannot improve it
        SAMRecord primary = unpairedPrimaryRecord(TX_CONTIG, 100, "50M");
        primary.setReadBases(bases("A".repeat(40) + "C".repeat(10)));

        List<SAMRecord> emitted = process(List.of(primary));

        assertEquals(1, emitted.size());
        assertTrue(emitted.get(0).getReadUnmappedFlag());
    }

    @Test
    public void testLowAsPrimaryUnmapDropsItsSupplementary()
    {
        // the AS-floor unmap happens during decide, so the supp-orphan gate sees the unmapped primary and drops the supplementary.
        // Unmapping only at emit would leave the supp with an SA referencing a primary emitted as unmapped, a dangling locus for
        // REDUX FragmentCoords. The supp's SA lifts cleanly, so without the decide-time unmap this emits two records, not one.
        SAMRecord primary = unpairedPrimaryRecord(TX_CONTIG, 100, "50M");
        primary.setReadBases(bases("A".repeat(40) + "C".repeat(10)));
        SAMRecord supp = unpairedSupplementaryRecord(TX_CONTIG, 110, "30M", TX_CONTIG + ",100,+,50M,0,0;");

        List<SAMRecord> emitted = process(List.of(primary, supp));

        assertEquals(1, emitted.size());
        assertTrue(emitted.get(0).getReadUnmappedFlag());
        assertFalse(emitted.get(0).getSupplementaryAlignmentFlag());
    }

    @Test
    public void testMultimapperMatesColocatedAtOneLocus()
    {
        // a fully-overlapping short-insert pair whose mates map equally well (NM 0, tied genomic score) to two genomic copies:
        // the fragment must not be torn across the copies, so both mates land on one chromosome and the other goes to XA
        String seq = "ACGTTGCA".repeat(7).substring(0, 55);
        RefGenomeInterface ref = new TestGenome()
                .with("chr5", 300, 'A').with("chr10", 300, 'A')
                .set("chr5", 100, seq).set("chr10", 100, seq)
                .asRefGenome();

        SAMRecord mate1 = primaryRecord("frag", "chr5", 100, "55M");
        mate1.setMappingQuality(0);
        mate1.setReadNegativeStrandFlag(true);
        mate1.setProperPairFlag(false);
        mate1.setReadBases(bases(seq));
        mate1.setAttribute("XA", "chr10,-100,55M,0;");

        SAMRecord mate2 = secondMateRecord("frag", "chr10", 100, "55M");
        mate2.setMappingQuality(0);
        mate2.setProperPairFlag(false);
        mate2.setReadBases(bases(seq));
        mate2.setAttribute("XA", "chr5,+100,55M,0;");

        List<SAMRecord> emitted = process(List.of(mate1, mate2), noopSupplementary(), ref, null);

        assertEquals(2, emitted.size());
        SAMRecord out1 = emitted.stream().filter(SAMRecord::getFirstOfPairFlag).findFirst().orElseThrow();
        SAMRecord out2 = emitted.stream().filter(record -> !record.getFirstOfPairFlag()).findFirst().orElseThrow();

        assertFalse(out1.getReadUnmappedFlag());
        assertFalse(out2.getReadUnmappedFlag());
        assertEquals("both mates land on one chromosome", out1.getReferenceName(), out2.getReferenceName());
        assertEquals(out1.getReferenceName(), out1.getMateReferenceName());
        assertEquals(out2.getReferenceName(), out2.getMateReferenceName());

        String otherCopy = out1.getReferenceName().equals("chr5") ? "chr10" : "chr5";
        assertTrue(
                "other copy carried in XA",
                out1.getStringAttribute("XA") != null && out1.getStringAttribute("XA").contains(otherCopy));
    }

    @Test
    public void testGenomicSupplementaryMergeGetsXsFromAnnotation()
    {
        SAMRecord primary = unpairedPrimaryRecord(CHR_1, 150, "50M101S");
        SAMRecord supplementary = unpairedSupplementaryRecord(CHR_1, 300, "50S101M", CHR_1 + ",150,+,50M101S,0,0;");
        primary.setReadBases(bases("A".repeat(151)));
        supplementary.setReadBases(bases("A".repeat(151)));

        RefGenomeInterface ref = new TestGenome().with(CHR_1, 1000, 'A').asRefGenome();
        List<SAMRecord> emitted = process(List.of(primary, supplementary), contigSupplementary(), ref, null);

        assertEquals(1, emitted.size());
        assertEquals("50M100N101M", emitted.get(0).getCigarString());
        assertEquals(Character.valueOf('+'), emitted.get(0).getAttribute("XS"));
    }

    @Test
    public void testSupplementaryXaCanSupplyTheClosestMergePlacement()
    {
        SAMRecord primary = unpairedPrimaryRecord(CHR_1, 1000, "50M50S");
        SAMRecord supplementary = unpairedSupplementaryRecord(
                "chr5", 5000, "50S50M", CHR_1 + ",1000,+,50M50S,60,0;");
        supplementary.setMappingQuality(0);
        supplementary.setAttribute("XA", CHR_1 + ",+1200,50S50M,0;");
        primary.setReadBases(bases("A".repeat(100)));
        supplementary.setReadBases(primary.getReadBases());

        RefGenomeInterface ref = new TestGenome().with(CHR_1, 2000, 'A').asRefGenome();
        LiftBackGroupProcessor processor = processor(
                supplementaryMerger(junctionIndex(Collections.emptySet()), refGenome(CHR_1, REF_BASES)),
                ref, null);
        List<SAMRecord> emitted = new ArrayList<>();
        processor.processNameGroup(List.of(primary, supplementary), emitted::add);

        assertEquals(1, emitted.size());
        assertEquals(CHR_1, emitted.get(0).getReferenceName());
        assertEquals(1000, emitted.get(0).getAlignmentStart());
        assertEquals("50M150N50M", emitted.get(0).getCigarString());
    }

    @Test
    public void testSelectedSupplementaryXaIsEmittedWhenMergeFails()
    {
        SAMRecord primary = unpairedPrimaryRecord(CHR_1, 1000, "100M");
        SAMRecord supplementary = unpairedSupplementaryRecord(
                "chr5", 5000, "50S50M", CHR_1 + ",1000,+,100M,60,0;");
        supplementary.setMappingQuality(0);
        supplementary.setAttribute("XA", CHR_1 + ",+1200,50S50M,0;");
        primary.setReadBases(bases("A".repeat(100)));
        supplementary.setReadBases(primary.getReadBases());

        RefGenomeInterface ref = new TestGenome()
                .with(CHR_1, 2000, 'A')
                .with("chr5", 6000, 'A')
                .asRefGenome();
        List<SAMRecord> emitted = process(
                List.of(primary, supplementary),
                supplementaryMerger(junctionIndex(Collections.emptySet()), refGenome(CHR_1, REF_BASES)),
                ref, null);

        assertEquals(2, emitted.size());
        SAMRecord emittedSupplementary = emitted.stream()
                .filter(SAMRecord::getSupplementaryAlignmentFlag)
                .findFirst().orElseThrow();
        assertEquals(CHR_1, emittedSupplementary.getReferenceName());
        assertEquals(1200, emittedSupplementary.getAlignmentStart());
        assertEquals("50S50M", emittedSupplementary.getCigarString());
        assertEquals("chr5,+5000,50S50M,0;", emittedSupplementary.getStringAttribute("XA"));
        assertEquals(0, emittedSupplementary.getMappingQuality());
        assertTrue(emittedSupplementary.getStringAttribute("SA").startsWith(CHR_1 + ",1000,"));
        assertEquals(Integer.valueOf(50), emittedSupplementary.getIntegerAttribute("AS"));
        assertEquals(Integer.valueOf(0), emittedSupplementary.getIntegerAttribute("NM"));
    }

    // bwa emits a pair with both ends unmapped as flags 77/141. Clearing the mate-unmapped bit leaves a record claiming a mapped
    // mate with RNEXT unset, which REDUX rejects with htsjdk's INVALID_FLAG_MATE_UNMAPPED.
    @Test
    public void testBothEndsUnmappedPairKeepsMateUnmappedFlag()
    {
        SAMRecord first = pairedUnmappedRecord("frag1", true);
        first.setMateUnmappedFlag(true);

        SAMRecord second = pairedUnmappedRecord("frag1", false);
        second.setMateUnmappedFlag(true);

        List<SAMRecord> emitted = process(List.of(first, second));

        assertEquals(2, emitted.size());
        for(SAMRecord record : emitted)
        {
            String side = record.getFirstOfPairFlag() ? "first" : "second";
            assertEquals(side + " RNEXT", NO_CHROMOSOME_NAME, record.getMateReferenceName());
            assertEquals(side + " flags", record.getFirstOfPairFlag() ? 77 : 141, record.getFlags());
            assertTrue(side + " read should stay unmapped", record.getReadUnmappedFlag());
            assertTrue(side + " mate-unmapped flag should survive the lift", record.getMateUnmappedFlag());
        }
    }

    // junctions built from the same sidecar entry the selector lifts against, so the intron coords and chromosome key match
    // what the lift emits: chr1 introns 200-299 and 400-499 between the three exons
    private static SupplementaryMerger contigSupplementary()
    {
        return supplementaryMerger(EnsemblAnnotationIndex.fromContigEntries(List.of(threeExonContig())), refGenome(CHR_1, REF_BASES));
    }

    private static List<SAMRecord> processOnSpliceSiteGenome(final List<SAMRecord> group)
    {
        RefGenomeInterface ref = new TestGenome().with(CHR_1, 2000, 'A')
                .set(CHR_1, 200, "GT").set(CHR_1, 298, "AG")
                .set(CHR_1, 400, "GT").set(CHR_1, 498, "AG").asRefGenome();
        SupplementaryMerger supplementaryMerger = supplementaryMerger(
                EnsemblAnnotationIndex.fromContigEntries(List.of(threeExonContig())), ref);
        return process(group, supplementaryMerger, ref, null);
    }

    @Test
    public void testOverhangCollapseAlsoRunsOnASupplementary()
    {
        // a weak 2M overhang before a supplementary's splice junction must be collapsed like a primary's. Left ungated the 2M
        // block is the fragment's lowest mapped coordinate and becomes the reported fusion junction, two bases of evidence
        // standing in for the real anchor past the N gap.
        RefGenomeInterface ref = new TestGenome()
                .with(CHR_1, 6000, 'A')
                .asRefGenome();

        // the primary's matched bases stop at 50 and the supplementary's resume at 100, so the read-coverage gap refuses the merge
        // and the supplementary is emitted on its own, which is where an ungated overhang survives
        SAMRecord primary = unpairedPrimaryRecord(CHR_1, 5000, "50M101S");
        primary.setReadBases(bases("A".repeat(151)));

        SAMRecord supp = unpairedSupplementaryRecord(CHR_1, 1000, "99S2M100N50M", CHR_1 + ",5000,+,50M101S,60,0;");
        supp.setReadBases(primary.getReadBases());

        List<SAMRecord> emitted = process(List.of(primary, supp), contigSupplementary(), ref, null);

        SAMRecord emittedPrimary = emitted.stream().filter(x -> !x.getSupplementaryAlignmentFlag()).findFirst().orElse(null);
        SAMRecord emittedSupp = emitted.stream().filter(SAMRecord::getSupplementaryAlignmentFlag).findFirst().orElse(null);
        assertTrue(emittedPrimary != null);
        assertTrue(emittedSupp != null);
        assertEquals(5000, emittedPrimary.getAlignmentStart());
        assertEquals("50M101S", emittedPrimary.getCigarString());
        assertEquals(1001, emittedSupp.getAlignmentStart());
        assertEquals("151M", emittedSupp.getCigarString());
        assertEquals(Integer.valueOf(0), emittedPrimary.getIntegerAttribute("NM"));
        assertEquals(Integer.valueOf(0), emittedSupp.getIntegerAttribute("NM"));
        assertEquals(CHR_1 + ",1001,+,151M,60,0", emittedPrimary.getStringAttribute("SA"));
        assertEquals(CHR_1 + ",5000,+,50M101S,60,0", emittedSupp.getStringAttribute("SA"));
    }

    @Test
    public void testSupplementarySaTagRewrittenToGenomicCoords()
    {
        // the primary has no terminal soft clip so the supplementary is not merged in; both keep a tx-contig SA to rewrite.
        SAMRecord primary = primaryRecord("frag8", TX_CONTIG, 51, "100M");
        primary.setAttribute(SUPPLEMENTARY_ATTRIBUTE, TX_CONTIG + ",197,+,50M,60,0;");
        primary.setReadBases(bases("A".repeat(100)));
        SAMRecord supplementary = supplementaryRecord("frag8", TX_CONTIG, 197, "50M");
        supplementary.setAttribute(SUPPLEMENTARY_ATTRIBUTE, TX_CONTIG + ",51,+,100M,60,0;");
        supplementary.setReadBases(bases("A".repeat(50)));
        SAMRecord mateRecord = secondMateRecord("frag8", CHR_1, 600, "50M");
        mateRecord.setReadBases(bases("A".repeat(50)));

        List<SAMRecord> emitted = processOnSpliceSiteGenome(List.of(primary, supplementary, mateRecord));

        assertEquals(3, emitted.size());
        SAMRecord emittedPrimary = emitted.get(0);
        SAMRecord emittedSupplementary = emitted.get(1);
        assertTrue(emittedSupplementary.getSupplementaryAlignmentFlag());
        assertEquals(CHR_1 + ",396,+,4M100N46M,60,0", emittedPrimary.getStringAttribute(SUPPLEMENTARY_ATTRIBUTE));
        assertEquals(CHR_1 + ",150,+,50M100N50M,60,0", emittedSupplementary.getStringAttribute(SUPPLEMENTARY_ATTRIBUTE));
        assertEquals(CHR_1, emittedSupplementary.getReferenceName());
        assertEquals(396, emittedSupplementary.getAlignmentStart());
        assertEquals("4M100N46M", emittedSupplementary.getCigarString());
        assertEquals(CHR_1, emittedPrimary.getMateReferenceName());
        assertEquals(600, emittedPrimary.getMateAlignmentStart());
        assertEquals(CHR_1, emittedSupplementary.getMateReferenceName());
        assertEquals(600, emittedSupplementary.getMateAlignmentStart());
    }

    @Test
    public void testTerminalSoftclipIsPreserved()
    {
        // TARS does not opportunistically turn a terminal soft clip into matches.
        // Liftback preserves a terminal soft clip unless an overhang collapse or supplementary merge changes it.
        SAMRecord genomic = primaryRecord("genomic", CHR_1, 1000, "50M10S");
        genomic.setReadBases(bases("A".repeat(60)));
        SAMRecord genomicMate = secondMateRecord("genomic", CHR_1, 1500, "50M");
        genomicMate.setReadBases(bases("A".repeat(50)));
        SAMRecord emittedGenomic = processOnSpliceSiteGenome(List.of(genomic, genomicMate)).get(0);
        assertEquals(CHR_1, emittedGenomic.getReferenceName());
        assertEquals(1000, emittedGenomic.getAlignmentStart());
        assertEquals("50M10S", emittedGenomic.getCigarString());

        SAMRecord transcript = primaryRecord("transcript", TX_CONTIG, 1, "40M10S");
        transcript.setReadBases(bases("A".repeat(50)));
        SAMRecord transcriptMate = secondMateRecord("transcript", CHR_1, 1500, "50M");
        transcriptMate.setReadBases(bases("A".repeat(50)));
        SAMRecord emittedTranscript = processOnSpliceSiteGenome(List.of(transcript, transcriptMate)).get(0);
        assertEquals(CHR_1, emittedTranscript.getReferenceName());
        assertEquals(100, emittedTranscript.getAlignmentStart());
        assertEquals("40M10S", emittedTranscript.getCigarString());
    }

    @Test
    public void testSupplementaryCanMergeWithXaPlacementBeforePrimaryChoice()
    {
        // the supported splice is the primary's XA placement plus the supplementary, not the primary placement.
        SAMRecord primary = primaryRecord("frag7", CHR_1, 900, "50M50S");
        primary.setMappingQuality(0);
        primary.setAttribute("XA", CHR_1 + ",+150,50M50S,0");
        primary.setAttribute(SUPPLEMENTARY_ATTRIBUTE, CHR_1 + ",300,+,50S50M,0,0;");
        primary.setReadBases(bases("A".repeat(100)));
        SAMRecord supplementary = supplementaryRecord("frag7", CHR_1, 300, "50S50M");
        supplementary.setMappingQuality(0);
        supplementary.setAttribute(SUPPLEMENTARY_ATTRIBUTE, CHR_1 + ",900,+,50M50S,0,0;");
        supplementary.setReadBases(bases("A".repeat(100)));
        SAMRecord mateRecord = secondMateRecord("frag7", CHR_1, 400, "50M");
        mateRecord.setReadBases(bases("A".repeat(50)));

        List<SAMRecord> emitted = processOnSpliceSiteGenome(List.of(primary, supplementary, mateRecord));

        assertEquals(2, emitted.size());
        SAMRecord emittedPrimary = emitted.get(0);
        assertEquals(CHR_1, emittedPrimary.getReferenceName());
        assertEquals(150, emittedPrimary.getAlignmentStart());
        assertEquals("50M100N50M", emittedPrimary.getCigarString());
        assertEquals(0, emittedPrimary.getMappingQuality());
        assertEquals(CHR_1 + ",+900,50M50S,0;", emittedPrimary.getStringAttribute("XA"));
        assertFalse(emitted.get(1).getSupplementaryAlignmentFlag());
    }

    @Test
    public void testPairWithSupplementariesAndXaTakesEveryStep()
    {
        SAMRecord r1 = pairedRecord("pair", true, CHR_1, 150, "50M50S", false);
        r1.setMappingQuality(0);
        r1.setAttribute("XA", TX_CONTIG + ",+51,50M50S,0;" + TX_CONTIG + ",+56,50M50S,0;" + CHR_1 + ",+1650,50M50S,0;");
        r1.setAttribute("SA", CHR_1 + ",300,+,50S50M,0,0;");
        mate(r1, 350, true);

        SAMRecord r1Supplementary = pairedRecord("pair", true, CHR_1, 300, "50S50M", false);
        r1Supplementary.setSupplementaryAlignmentFlag(true);
        r1Supplementary.setMappingQuality(0);
        r1Supplementary.setAttribute("XA", TX_CONTIG + ",+101,50S50M,0;" + CHR_1 + ",+1800,50S50M,0;");
        r1Supplementary.setAttribute("SA", CHR_1 + ",150,+,50M50S,0,0;");
        mate(r1Supplementary, 350, true);

        SAMRecord r2 = pairedRecord("pair", false, CHR_1, 350, "50M50S", true);
        r2.setMappingQuality(0);
        r2.setAttribute("XA", TX_CONTIG + ",-151,50M50S,0;" + CHR_1 + ",-1200,50M50S,0;");
        r2.setAttribute("SA", CHR_1 + ",500,-,50S50M,0,0;");
        mate(r2, 150, false);

        SAMRecord r2Supplementary = pairedRecord("pair", false, CHR_1, 500, "50S50M", true);
        r2Supplementary.setSupplementaryAlignmentFlag(true);
        r2Supplementary.setMappingQuality(0);
        r2Supplementary.setAttribute("XA", TX_CONTIG + ",-201,50S50M,0;" + CHR_1 + ",-1400,50S50M,0;");
        r2Supplementary.setAttribute("SA", CHR_1 + ",350,-,50M50S,0,0;");
        mate(r2Supplementary, 150, false);

        List<SAMRecord> written = processOnSpliceSiteGenome(List.of(r1, r1Supplementary, r2, r2Supplementary));

        assertEquals(2, written.size());

        SAMRecord writtenR1 = written.get(0);
        assertEquals(150, writtenR1.getAlignmentStart());
        assertEquals("50M100N50M", writtenR1.getCigarString());
        assertEquals(0, writtenR1.getMappingQuality());
        assertEquals("1,+1650,50M50S,0;", writtenR1.getStringAttribute("XA"));
        assertNull(writtenR1.getStringAttribute("SA"));
        assertEquals(100, (int) writtenR1.getIntegerAttribute("AS"));
        assertEquals('+', writtenR1.getAttribute("XS"));
        assertEquals(350, writtenR1.getMateAlignmentStart());
        assertEquals(400, writtenR1.getInferredInsertSize());

        SAMRecord writtenR2 = written.get(1);
        assertEquals(350, writtenR2.getAlignmentStart());
        assertEquals("50M100N50M", writtenR2.getCigarString());
        assertEquals(0, writtenR2.getMappingQuality());
        assertEquals("1,-1200,50M50S,0;", writtenR2.getStringAttribute("XA"));
        assertNull(writtenR2.getStringAttribute("SA"));
        assertEquals(150, writtenR2.getMateAlignmentStart());
        assertEquals(-400, writtenR2.getInferredInsertSize());
    }

    private static void mate(final SAMRecord record, final int matePos, final boolean mateNegativeStrand)
    {
        record.setMateReferenceName(CHR_1);
        record.setMateAlignmentStart(matePos);
        record.setMateNegativeStrandFlag(mateNegativeStrand);
    }
}
