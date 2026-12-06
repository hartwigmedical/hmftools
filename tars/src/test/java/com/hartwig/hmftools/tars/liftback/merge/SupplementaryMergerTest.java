package com.hartwig.hmftools.tars.liftback.merge;

import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.bases;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.common.test.MockRefGenome;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.TarsTestFixtures;
import com.hartwig.hmftools.tars.liftback.TarsTestFixtures.TestGenome;

import org.jetbrains.annotations.Nullable;
import org.junit.Test;

public class SupplementaryMergerTest
{
    private static final String CHR1 = "chr1";
    private static final String CHR2 = "chr2";
    private static final int READ_LEN = 151;
    private static final String REF_BASES = "A".repeat(35_000_000);

    private final MockRefGenome mRefGenome;

    public SupplementaryMergerTest()
    {
        mRefGenome = new MockRefGenome(true);
        mRefGenome.RefGenomeMap.put(CHR1, REF_BASES);
        mRefGenome.RefGenomeMap.put("chr5", REF_BASES);
    }

    private static Set<ChrBaseRegion> annotated(final ChrBaseRegion... introns)
    {
        return new HashSet<>(Arrays.asList(introns));
    }

    private static LiftedRead placement(
            final String chrom, final boolean forward, final int readLen, final int primStart,
            final String primCigar, final SupplementaryRecord... supps)
    {
        List<LiftedRecord> liftedRecords = new ArrayList<>(List.of(new LiftedRecord(
                0, 0, List.of(new LiftedAlignment(chrom, primStart, primCigar, 0, false, forward, null)))));

        for(SupplementaryRecord supp : groupByRecord(supps))
        {
            while(liftedRecords.size() <= supp.recordIndex())
            {
                liftedRecords.add(LiftedRecord.unmapped());
            }
            liftedRecords.set(supp.recordIndex(), new LiftedRecord(supp.mapQuality(), 0, supp.alignments()));
        }
        return new LiftedRead(bases("A".repeat(readLen)), liftedRecords);
    }

    // alignments given with the same record index are one supplementary record's own alignment and XA alternates
    private static List<SupplementaryRecord> groupByRecord(final SupplementaryRecord... supps)
    {
        Map<Integer, SupplementaryRecord> records = new LinkedHashMap<>();
        for(SupplementaryRecord supp : supps)
        {
            SupplementaryRecord existing = records.get(supp.recordIndex());
            if(existing == null)
            {
                records.put(supp.recordIndex(), supp);
                continue;
            }
            List<LiftedAlignment> alignments = new ArrayList<>(existing.alignments());
            alignments.addAll(supp.alignments());
            records.put(supp.recordIndex(), new SupplementaryRecord(existing.recordIndex(), existing.mapQuality(), alignments));
        }
        return new ArrayList<>(records.values());
    }

    private static SupplementaryRecord supp(
            final int index, final String chrom, final boolean forward, final int start,
            final String cigar, final int mapQuality)
    {
        return new SupplementaryRecord(
                index, mapQuality, List.of(new LiftedAlignment(chrom, start, cigar, 0, false, forward, null)));
    }

    private SupplementaryMerger defaultMerger(final Set<ChrBaseRegion> annotated)
    {
        return TarsTestFixtures.supplementaryMerger(TarsTestFixtures.junctionIndex(annotated), mRefGenome);
    }

    private static void assertNotMerged(final SupplementaryMerger merger, final LiftedRead placement)
    {
        assertNull(merge(merger, placement));
    }

    @Nullable
    private static LiftedAlignment merge(final SupplementaryMerger merger, final LiftedRead read)
    {
        List<LiftedAlignment> alignments = new SupplementaryAlignmentResolver(merger)
                .addMergedAlignments(read.liftedRecords(), read.readBases()).liftedAlignments();
        return alignments.size() > 1 ? alignments.get(1) : null;
    }

    @Test
    public void testRejectJunctionShiftThatEmptiesAnchorBlock()
    {
        assertNotMerged(
                defaultMerger(annotated()),
                placement(
                        CHR1, true, 100, 1000, "40M10D2M58S",
                        supp(1, CHR1, true, 2000, "38S62M", 60)));
    }

    @Test
    public void testRightExtendCleanMerge()
    {
        int primStart = 31448368;
        String primCigar = "94M57S";
        int suppStart = 31448541;
        String suppCigar = "94S57M";

        ChrBaseRegion annotatedIntron = new ChrBaseRegion(CHR1, 31448462, 31448540);
        SupplementaryRecord supp = supp(1, CHR1, true, suppStart, suppCigar, 60);
        LiftedRead cand = placement(CHR1, true, READ_LEN, primStart, primCigar, supp);

        LiftedAlignment merged = merge(defaultMerger(annotated(annotatedIntron)), cand);

        assertNotNull(merged);
        assertEquals("94M79N57M", merged.liftedCigar());
        assertEquals(primStart, merged.liftedPosition().Position);
        assertEquals(1, merged.mergedSupplementaryIndices().size());
        assertEquals(Integer.valueOf(1), merged.mergedSupplementaryIndices().get(0));
        assertEquals(1, merged.mergedSupplementaryIntrons().size());
        assertEquals(annotatedIntron, merged.mergedSupplementaryIntrons().get(0));
        assertEquals(1, merged.mergedSupplementaryIndices().size());
    }

    @Test
    public void testMergeAcrossPreCollapsedTerminalClip()
    {
        int primStart = 1051270;
        String primCigar = "100M51S";
        int suppStart = 1051525;
        String suppCigar = "99S52M";

        ChrBaseRegion annotatedIntron = new ChrBaseRegion(CHR1, 1051370, 1051525);
        SupplementaryRecord supp = supp(1, CHR1, true, suppStart, suppCigar, 60);
        LiftedRead cand = placement(CHR1, true, READ_LEN, primStart, primCigar, supp);

        LiftedAlignment merged = merge(defaultMerger(annotated(annotatedIntron)), cand);

        assertNotNull(merged);
        assertEquals("100M156N51M", merged.liftedCigar());
        assertEquals(primStart, merged.liftedPosition().Position);
        assertEquals(annotatedIntron, merged.mergedSupplementaryIntrons().get(0));
    }

    @Test
    public void testLeftExtendCleanMerge()
    {
        int suppStart = 31448368;
        String suppCigar = "57M94S";
        int primStart = 31448541;
        String primCigar = "57S94M";

        ChrBaseRegion intron = new ChrBaseRegion(CHR1, 31448425, 31448540);
        SupplementaryRecord supp = supp(1, CHR1, true, suppStart, suppCigar, 60);
        LiftedRead cand = placement(CHR1, true, READ_LEN, primStart, primCigar, supp);

        LiftedAlignment merged = merge(defaultMerger(annotated(intron)), cand);

        assertNotNull(merged);
        assertEquals("57M116N94M", merged.liftedCigar());
        assertEquals(suppStart, merged.liftedPosition().Position);
    }

    @Test
    public void testOneMergePerTerminalSoftClip()
    {
        int primStart = 1000;
        String primCigar = "50M101S";
        int suppMidStart = 2000;
        String suppMidCigar = "50S60M41S";
        int suppLastStart = 3000;
        String suppLastCigar = "110S41M";

        Set<ChrBaseRegion> set = annotated(
                new ChrBaseRegion(CHR1, 1050, 1999),
                new ChrBaseRegion(CHR1, 2060, 2999));

        LiftedRead cand = placement(
                CHR1, true, READ_LEN, primStart, primCigar,
                supp(1, CHR1, true, suppMidStart, suppMidCigar, 60),
                supp(2, CHR1, true, suppLastStart, suppLastCigar, 60));

        LiftedAlignment merged = merge(defaultMerger(set), cand);

        assertNotNull(merged);
        assertEquals("50M950N60M41S", merged.liftedCigar());
        assertEquals(primStart, merged.liftedPosition().Position);
        assertEquals(List.of(1), merged.mergedSupplementaryIndices());
        assertEquals(List.of(new ChrBaseRegion(CHR1, 1050, 1999)), merged.mergedSupplementaryIntrons());
    }

    @Test
    public void testMergeWhenPrimaryAlreadyHasInternalN()
    {
        int primStart = 1000;
        String primCigar = "50M200N40M61S";
        int suppStart = 1500;
        String suppCigar = "90S61M";

        Set<ChrBaseRegion> set = annotated(new ChrBaseRegion(CHR1, 1290, 1499));

        LiftedRead cand = placement(
                CHR1, true, READ_LEN, primStart, primCigar,
                supp(1, CHR1, true, suppStart, suppCigar, 60));

        LiftedAlignment merged = merge(defaultMerger(set), cand);

        assertNotNull(merged);
        assertEquals("50M200N40M210N61M", merged.liftedCigar());
    }

    @Test
    public void testPrimaryWithoutSoftClipDoesNotMerge()
    {
        SupplementaryMerger merger = defaultMerger(annotated(new ChrBaseRegion(CHR1, 1095, 1499)));

        assertNotMerged(
                merger,
                placement(
                        CHR1, true, READ_LEN, 1000, "151M",
                        supp(1, CHR1, true, 2000, "90S61M", 60)));
    }

    @Test
    public void testSupplementaryOnAnotherChromosomeDoesNotMerge()
    {
        SupplementaryMerger merger = defaultMerger(annotated(new ChrBaseRegion(CHR1, 1095, 1499)));

        assertNotMerged(
                merger,
                placement(
                        CHR1, true, READ_LEN, 1001, "94M57S",
                        supp(1, CHR2, true, 1500, "90S61M", 60)));
    }

    @Test
    public void testSupplementaryOnOppositeStrandDoesNotMerge()
    {
        SupplementaryMerger merger = defaultMerger(annotated(new ChrBaseRegion(CHR1, 1095, 1499)));

        assertNotMerged(
                merger,
                placement(
                        CHR1, true, READ_LEN, 1001, "94M57S",
                        supp(1, CHR1, false, 1500, "90S61M", 60)));
    }

    @Test
    public void testIntronBelowMinimumLengthDoesNotMerge()
    {
        SupplementaryMerger merger = defaultMerger(annotated(new ChrBaseRegion(CHR1, 1095, 1499)));

        assertNotMerged(
                merger,
                placement(
                        CHR1, true, READ_LEN, 1000, "94M57S",
                        supp(1, CHR1, true, 1100, "94S57M", 60)));
    }

    @Test
    public void testIntronAboveMaximumLengthDoesNotMerge()
    {
        SupplementaryMerger merger = defaultMerger(annotated(new ChrBaseRegion(CHR1, 1095, 1499)));

        assertNotMerged(
                merger,
                placement(
                        CHR1, true, READ_LEN, 1000, "94M57S",
                        supp(1, CHR1, true, 2_001_095, "94S57M", 60)));
    }

    @Test
    public void testShortPrimaryAnchorNowMerges()
    {
        ChrBaseRegion intron = new ChrBaseRegion(CHR1, 1002, 1099);
        LiftedRead cand = placement(
                CHR1, true, READ_LEN, 1000, "2M149S",
                supp(1, CHR1, true, 1100, "2S149M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated(intron)), cand);

        assertNotNull(merged);
        assertEquals("2M98N149M", merged.liftedCigar());
    }

    @Test
    public void testShortSuppAnchorNowMerges()
    {
        ChrBaseRegion intron = new ChrBaseRegion(CHR1, 1050, 1099);
        LiftedRead cand = placement(
                CHR1, true, 50, 1000, "49M1S",
                supp(1, CHR1, true, 1100, "49S1M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated(intron)), cand);

        assertNotNull(merged);
        assertEquals("49M51N1M", merged.liftedCigar());
    }

    @Test
    public void testAcceptNovelJunction()
    {
        LiftedRead cand = placement(
                CHR1, true, READ_LEN, 1000, "94M57S",
                supp(1, CHR1, true, 1200, "94S57M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated()), cand);

        assertNotNull(merged);
        assertEquals("94M106N57M", merged.liftedCigar());
    }

    @Test
    public void testIndelNextToSoftClipDoesNotMerge()
    {
        SupplementaryMerger merger = defaultMerger(annotated(
                new ChrBaseRegion(CHR1, 1091, 1199),
                new ChrBaseRegion(CHR1, 1095, 1199),
                new ChrBaseRegion(CHR1, 1095, 1499)));

        assertNotMerged(
                merger,
                placement(
                        CHR1, true, READ_LEN, 1000, "90M4I57S",
                        supp(1, CHR1, true, 1200, "94S57M", 60)));
    }

    @Test
    public void testReadOverlapAboveMaximumDoesNotMerge()
    {
        SupplementaryMerger merger = defaultMerger(annotated(
                new ChrBaseRegion(CHR1, 1091, 1199),
                new ChrBaseRegion(CHR1, 1095, 1199),
                new ChrBaseRegion(CHR1, 1095, 1499)));

        assertNotMerged(
                merger,
                placement(
                        CHR1, true, READ_LEN, 1001, "94M57S",
                        supp(1, CHR1, true, 1500, "80S71M", 60)));
    }

    @Test
    public void testUncoveredReadBasesDoNotMerge()
    {
        SupplementaryMerger merger = defaultMerger(annotated(
                new ChrBaseRegion(CHR1, 1091, 1199),
                new ChrBaseRegion(CHR1, 1095, 1199),
                new ChrBaseRegion(CHR1, 1095, 1499)));

        assertNotMerged(
                merger,
                placement(
                        CHR1, true, READ_LEN, 1001, "94M57S",
                        supp(1, CHR1, true, 1500, "110S41M", 60)));
    }

    @Test
    public void testSupplementaryStartingInsidePrimaryDoesNotMerge()
    {
        SupplementaryMerger merger = defaultMerger(annotated(
                new ChrBaseRegion(CHR1, 1091, 1199),
                new ChrBaseRegion(CHR1, 1095, 1199),
                new ChrBaseRegion(CHR1, 1095, 1499)));

        assertNotMerged(
                merger,
                placement(
                        CHR1, true, READ_LEN, 1001, "94M57S",
                        supp(1, CHR1, true, 1080, "94S57M", 60)));
    }

    @Test
    public void testSupplementaryClippedOnSameSideDoesNotMerge()
    {
        SupplementaryMerger merger = defaultMerger(annotated(
                new ChrBaseRegion(CHR1, 1091, 1199),
                new ChrBaseRegion(CHR1, 1095, 1199),
                new ChrBaseRegion(CHR1, 1095, 1499)));

        assertNotMerged(
                merger,
                placement(
                        CHR1, true, READ_LEN, 1000, "94M57S",
                        supp(1, CHR1, true, 1200, "61M90S", 60)));
    }

    @Test
    public void testPrimaryBothSidesClippedRightExtendAccepted()
    {
        LiftedRead cand = placement(
                CHR1, true, READ_LEN, 1001, "5S90M56S",
                supp(1, CHR1, true, 1500, "95S56M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated()), cand);

        assertNotNull(merged);
        assertEquals("5S90M409N56M", merged.liftedCigar());
        assertEquals(1001, merged.liftedPosition().Position);
    }

    @Test
    public void testPrimaryBothSidesClippedLeftExtendAccepted()
    {
        LiftedRead cand = placement(
                CHR1, true, READ_LEN, 1001, "5S90M56S",
                supp(1, CHR1, true, 500, "5M146S", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated()), cand);

        assertNotNull(merged);
        assertEquals("5M496N90M56S", merged.liftedCigar());
        assertEquals(500, merged.liftedPosition().Position);
    }

    @Test
    public void testPrimaryBothSidesClippedChainMergesBothSupps()
    {
        SupplementaryRecord right = supp(1, CHR1, true, 1500, "95S56M", 60);
        SupplementaryRecord left = supp(2, CHR1, true, 500, "5M146S", 60);
        LiftedRead cand = placement(CHR1, true, READ_LEN, 1001, "5S90M56S", right, left);

        LiftedAlignment merged = merge(defaultMerger(annotated()), cand);

        assertNotNull(merged);
        assertEquals("5M496N90M409N56M", merged.liftedCigar());
        assertEquals(500, merged.liftedPosition().Position);
        assertEquals(2, merged.mergedSupplementaryIndices().size());
    }

    @Test
    public void testMultipleSuppsInReachSkipsMerge()
    {
        ChrBaseRegion intron = new ChrBaseRegion(CHR1, 1095, 1499);
        LiftedRead cand = placement(
                CHR1, true, READ_LEN, 1001, "94M57S",
                supp(1, CHR1, true, 1500, "94S57M", 60),
                supp(2, CHR1, true, 1500, "94S57M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated(intron)), cand);

        assertNull(merged);
    }

    @Test
    public void testPrimaryMapQualityZeroStillMerges()
    {
        ChrBaseRegion intron = new ChrBaseRegion(CHR1, 31448462, 31448540);
        LiftedRead cand = placement(
                CHR1, true, READ_LEN, 31448368, "94M57S",
                supp(1, CHR1, true, 31448541, "94S57M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated(intron)), cand);

        assertNotNull(merged);
    }

    @Test
    public void testTwoValidSuppsSameBoundaryRefusesToGuess()
    {
        ChrBaseRegion intron1 = new ChrBaseRegion(CHR1, 1095, 1499);
        ChrBaseRegion intron2 = new ChrBaseRegion(CHR1, 1095, 1799);
        LiftedRead cand = placement(
                CHR1, true, READ_LEN, 1001, "94M57S",
                supp(1, CHR1, true, 1500, "94S57M", 60),
                supp(2, CHR1, true, 1800, "94S57M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated(intron1, intron2)), cand);

        assertNull(merged);
    }

    @Test
    public void testDeletionPreferredOverCloserDuplication()
    {
        LiftedRead cand = placement(
                CHR1, true, READ_LEN, 1001, "94M57S",
                supp(1, CHR1, true, 900, "94S57M", 0),
                supp(1, CHR1, true, 1500, "94S57M", 0));

        LiftedAlignment merged = merge(defaultMerger(annotated()), cand);

        assertNotNull(merged);
        assertEquals("94M405N57M", merged.liftedCigar());
        assertEquals(List.of(1), merged.mergedSupplementaryIndices());
    }

    @Test
    public void testShortestDeletionWinsAcrossBothSides()
    {
        LiftedRead cand = placement(
                CHR1, true, READ_LEN, 1001, "5S90M56S",
                supp(1, CHR1, true, 1500, "95S56M", 60),
                supp(1, CHR1, true, 502, "5M146S", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated()), cand);

        assertNotNull(merged);
        assertEquals("5S90M409N56M", merged.liftedCigar());
    }

    @Test
    public void testAlternativePlacementsOfAbsorbedSupplementaryCannotBeReused()
    {
        LiftedRead cand = placement(
                CHR1, true, READ_LEN, 1001, "5S90M56S",
                supp(1, CHR1, true, 1500, "95S56M", 60),
                supp(1, CHR1, true, 500, "5M146S", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated()), cand);

        assertNotNull(merged);
        assertEquals("5S90M409N56M", merged.liftedCigar());
        assertEquals(1, merged.mergedSupplementaryIndices().size());
        assertEquals(List.of(1), merged.mergedSupplementaryIndices());
    }

    @Test
    public void testMergeWhenSuppMapQualityZero()
    {
        ChrBaseRegion intron = new ChrBaseRegion(CHR1, 1095, 1499);
        LiftedRead cand = placement(
                CHR1, true, READ_LEN, 1001, "94M57S",
                supp(1, CHR1, true, 1500, "94S57M", 0));

        LiftedAlignment merged = merge(defaultMerger(annotated(intron)), cand);

        assertNotNull(merged);
    }

    @Test
    public void testShortReadLength()
    {
        ChrBaseRegion intron = new ChrBaseRegion(CHR1, 1031, 1130);
        LiftedRead cand = placement(
                CHR1, true, 50, 1001, "30M20S",
                supp(1, CHR1, true, 1131, "30S20M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated(intron)), cand);

        assertNotNull(merged);
        assertEquals("30M100N20M", merged.liftedCigar());
    }

    @Test
    public void testComplementaryCigarsMergeAtExpectedJunction()
    {
        ChrBaseRegion annotatedIntron = new ChrBaseRegion(CHR1, 31448462, 31448539);
        LiftedRead cand = placement(
                CHR1, true, READ_LEN, 31448368, "94M57S",
                supp(1, CHR1, true, 31448540, "94S57M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated(annotatedIntron)), cand);

        assertNotNull(merged);
        assertEquals("94M78N57M", merged.liftedCigar());
        assertEquals(31448368, merged.liftedPosition().Position);
    }

    @Test
    public void testTwoBaseOverlapMergesAtAnnotatedJunction()
    {
        String chr5 = "chr5";
        ChrBaseRegion annotatedIntron = new ChrBaseRegion(chr5, 34937692, 34938857);
        LiftedRead cand = placement(
                chr5, true, READ_LEN, 34938856, "59S92M",
                supp(1, chr5, true, 34937631, "61M90S", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated(annotatedIntron)), cand);

        assertNotNull(merged);
        assertEquals("61M1166N90M", merged.liftedCigar());
        assertEquals(34937631, merged.liftedPosition().Position);
    }

    @Test
    public void testOverlapWithinTolerancePlacesJunctionOnAnnotated()
    {
        ChrBaseRegion annotated = new ChrBaseRegion(CHR1, 1095, 1503);
        LiftedRead cand = placement(
                CHR1, true, 151, 1001, "94M57S",
                supp(1, CHR1, true, 1500, "90S61M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated(annotated)), cand);

        assertNotNull(merged);
        assertEquals("94M409N57M", merged.liftedCigar());
        assertEquals(1001, merged.liftedPosition().Position);
        assertEquals(annotated, merged.mergedSupplementaryIntrons().get(0));
    }

    @Test
    public void testOverlapWithinTolerancePlacesJunctionOnAnnotatedAtTrustSuppEnd()
    {
        ChrBaseRegion annotated = new ChrBaseRegion(CHR1, 1092, 1497);
        LiftedRead cand = placement(
                CHR1, true, 151, 1000, "94M57S",
                supp(1, CHR1, true, 1498, "92S59M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated(annotated)), cand);

        assertNotNull(merged);
        assertEquals("92M406N59M", merged.liftedCigar());
    }

    @Test
    public void testOverlapWithinToleranceSeededPickAmongAnnotated()
    {
        ChrBaseRegion trustPrimary = new ChrBaseRegion(CHR1, 1095, 1499);
        ChrBaseRegion trustSupp = new ChrBaseRegion(CHR1, 1093, 1497);
        LiftedRead cand = placement(
                CHR1, true, 151, 1001, "94M57S",
                supp(1, CHR1, true, 1498, "92S59M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated(trustPrimary, trustSupp)), cand);

        assertNotNull(merged);
        assertEquals("94M405N57M", merged.liftedCigar());
        assertEquals(trustPrimary, merged.mergedSupplementaryIntrons().get(0));
    }

    @Test
    public void testOverlapExceedsToleranceRejected()
    {
        ChrBaseRegion annotated = new ChrBaseRegion(CHR1, 1095, 1499);
        LiftedRead cand = placement(
                CHR1, true, 151, 1001, "94M57S",
                supp(1, CHR1, true, 1500, "88S63M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated(annotated)), cand);

        assertNull(merged);
    }

    @Test
    public void testNoAnnotatedPositionWithDefaultsFallsBackToMidpoint()
    {
        LiftedRead cand = placement(
                CHR1, true, 151, 1001, "94M57S",
                supp(1, CHR1, true, 1500, "92S59M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated()), cand);

        assertNotNull(merged);
        assertEquals("93M407N58M", merged.liftedCigar());
    }

    private static SupplementaryMerger mergerWithRef(final Set<ChrBaseRegion> annotated, final TestGenome genome)
    {
        return TarsTestFixtures.supplementaryMerger(TarsTestFixtures.junctionIndex(annotated), genome.asRefGenome());
    }

    private static TestGenome refWithCanonicalIntron(final int chromLen, final int intronStart, final int intronEnd)
    {
        return new TestGenome().with(CHR1, chromLen, 'N')
                .set(CHR1, intronStart, "GT").set(CHR1, intronEnd - 1, "AG");
    }

    @Test
    public void testMotifScanPicksCanonicalGTagWhenUnannotated()
    {
        LiftedRead cand = placement(
                CHR1, true, 151, 1001, "94M57S",
                supp(1, CHR1, true, 1500, "94S57M", 60));

        LiftedAlignment merged = merge(mergerWithRef(
                Collections.emptySet(), refWithCanonicalIntron(2000, 1095, 1499)), cand);

        assertNotNull(merged);
        assertEquals("94M405N57M", merged.liftedCigar());
        assertEquals(new ChrBaseRegion(CHR1, 1095, 1499), merged.mergedSupplementaryIntrons().get(0));
    }

    @Test
    public void testMotifScanPicksAnnotatedOverMotifWhenBothPresent()
    {
        ChrBaseRegion annotated = new ChrBaseRegion(CHR1, 1095, 1499);
        TestGenome genome = new TestGenome().with(CHR1, 2000, 'N')
                .set(CHR1, 1093, "GT").set(CHR1, 1496, "AG");

        LiftedRead cand = placement(
                CHR1, true, 151, 1001, "94M57S",
                supp(1, CHR1, true, 1498, "92S59M", 60));

        LiftedAlignment merged = merge(mergerWithRef(annotated(annotated), genome), cand);

        assertNotNull(merged);
        assertEquals("94M405N57M", merged.liftedCigar());
        assertEquals(annotated, merged.mergedSupplementaryIntrons().get(0));
    }

    @Test
    public void testMotifScanPrefersCanonicalOverSemiCanonical()
    {
        TestGenome genome = new TestGenome().with(CHR1, 2000, 'N')
                .set(CHR1, 1095, "GC").set(CHR1, 1498, "AG")
                .set(CHR1, 1093, "GT").set(CHR1, 1496, "AG");

        LiftedRead cand = placement(
                CHR1, true, 151, 1001, "94M57S",
                supp(1, CHR1, true, 1498, "92S59M", 60));

        LiftedAlignment merged = merge(mergerWithRef(Collections.emptySet(), genome), cand);

        assertNotNull(merged);
        assertEquals("92M405N59M", merged.liftedCigar());
        assertEquals(new ChrBaseRegion(CHR1, 1093, 1497), merged.mergedSupplementaryIntrons().get(0));
    }

    @Test
    public void testMotifScanAcceptsReverseStrandCanonical()
    {
        TestGenome genome = new TestGenome().with(CHR1, 2000, 'N')
                .set(CHR1, 1095, "CT").set(CHR1, 1498, "AC");

        LiftedRead cand = placement(
                CHR1, true, 151, 1001, "94M57S",
                supp(1, CHR1, true, 1500, "94S57M", 60));

        LiftedAlignment merged = merge(mergerWithRef(Collections.emptySet(), genome), cand);

        assertNotNull(merged);
        assertEquals("94M405N57M", merged.liftedCigar());
    }

    @Test
    public void testMotifScanIgnoredWhenNoMotifAndNoAnnotated()
    {
        TestGenome genome = new TestGenome().with(CHR1, 2000, 'N');
        LiftedRead cand = placement(
                CHR1, true, 151, 1001, "94M57S",
                supp(1, CHR1, true, 1500, "94S57M", 60));

        LiftedAlignment merged = merge(mergerWithRef(Collections.emptySet(), genome), cand);

        assertNotNull(merged);
        assertEquals("94M405N57M", merged.liftedCigar());
    }

    @Test
    public void testMotifScanLeftExtendCanonical()
    {
        TestGenome genome = new TestGenome().with(CHR1, 2000, 'N')
                .set(CHR1, 1058, "GT").set(CHR1, 1498, "AG");

        LiftedRead cand = placement(
                CHR1, true, 151, 1500, "57S94M",
                supp(1, CHR1, true, 1001, "57M94S", 60));

        LiftedAlignment merged = merge(mergerWithRef(Collections.emptySet(), genome), cand);

        assertNotNull(merged);
        assertEquals("57M442N94M", merged.liftedCigar());
    }

    @Test
    public void testSuppWithInternalNBeforePrimaryClampedToItsFirstBlock()
    {
        LiftedRead cand = placement(
                CHR1, true, 151, 2000, "57S94M",
                supp(1, CHR1, true, 1000, "57M943N94M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated(new ChrBaseRegion(CHR1, 1057, 1999))), cand);

        assertNotNull(merged);
        assertEquals("57M943N94M", merged.liftedCigar());
        assertEquals(1000, merged.liftedPosition().Position);
        assertEquals(new ChrBaseRegion(CHR1, 1057, 1999), merged.mergedSupplementaryIntrons().get(0));
    }

    @Test
    public void testSuppWithInternalNPastPrimaryClampedToItsLastBlock()
    {
        LiftedRead cand = placement(
                CHR1, true, 151, 1000, "94M57S",
                supp(1, CHR1, true, 1000, "94M943N57M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated(new ChrBaseRegion(CHR1, 1094, 2036))), cand);

        assertNotNull(merged);
        assertEquals("94M943N57M", merged.liftedCigar());
        assertEquals(1000, merged.liftedPosition().Position);
        assertEquals(new ChrBaseRegion(CHR1, 1094, 2036), merged.mergedSupplementaryIntrons().get(0));
    }

    @Test
    public void testSuppWithInternalNInsidePrimarySpanNotClamped()
    {
        LiftedRead cand = placement(
                CHR1, true, 151, 900, "151M",
                supp(1, CHR1, true, 1000, "57M20N94M", 60));

        LiftedAlignment merged = merge(defaultMerger(annotated()), cand);

        assertNull(merged);
    }

    @Test
    public void testSupplementaryAlignmentSelectionOrder()
    {
        LiftedAlignment deletion = alignment(CHR1, true, 1800);
        LiftedAlignment duplication = alignment(CHR1, true, 900);
        LiftedAlignment inversion = alignment(CHR1, false, 1200);
        LiftedAlignment translocation = alignment(CHR2, true, 1010);

        assertEquals(
                List.of(deletion),
                pickedFor(true, record(1, 0, translocation, inversion, duplication, deletion)));
    }

    @Test
    public void testShortestSupplementaryAlignmentWithinType()
    {
        LiftedAlignment longDuplication = alignment(CHR1, true, 500);
        LiftedAlignment shortDuplication = alignment(CHR1, true, 900);
        LiftedAlignment longInversion = alignment(CHR1, false, 1800);
        LiftedAlignment shortInversion = alignment(CHR1, false, 1200);

        assertEquals(
                List.of(shortDuplication, shortInversion),
                pickedFor(true, record(1, 0, longDuplication, shortDuplication), record(2, 0, longInversion, shortInversion)));
    }

    @Test
    public void testPositiveMapQualityKeepsSupplementaryMainAlignment()
    {
        LiftedAlignment main = alignment(CHR2, true, 1010);
        LiftedAlignment deletion = alignment(CHR1, true, 1800);

        assertEquals(List.of(main), pickedFor(true, record(1, 20, main, deletion)));
    }

    @Test
    public void testSupplementaryPreferenceStopsPastOneMegabase()
    {
        LiftedAlignment distantDeletion = alignment(CHR1, true, 1_001_200);
        LiftedAlignment localInversion = alignment(CHR1, false, 1200);

        assertEquals(List.of(localInversion), pickedFor(true, record(1, 0, distantDeletion, localInversion)));
    }

    @Test
    public void testSupplementaryPreferenceIncludesOneMegabaseBoundary()
    {
        LiftedAlignment boundaryDeletion = alignment(CHR1, true, 1_001_094);
        LiftedAlignment localInversion = alignment(CHR1, false, 1200);

        assertEquals(List.of(boundaryDeletion), pickedFor(true, record(1, 0, localInversion, boundaryDeletion)));
    }

    @Test
    public void testMinusStrandSupplementaryDownstreamIsDeletion()
    {
        LiftedAlignment downstream = new LiftedAlignment(CHR1, 1200, "94S57M", 0, false, false, null);
        LiftedAlignment upstream = new LiftedAlignment(CHR1, 800, "94S57M", 0, false, false, null);

        assertEquals(List.of(downstream), pickedFor(false, record(1, 0, upstream, downstream)));
    }

    // the alignment covers the primary's 57 clipped bases; on the reverse strand they sit at the CIGAR's right end
    private static LiftedAlignment alignment(final String chromosome, final boolean forwardStrand, final int position)
    {
        return new LiftedAlignment(chromosome, position, forwardStrand ? "94S57M" : "57M94S", 0, false, forwardStrand, null);
    }

    private static SupplementaryRecord record(final int recordIndex, final int mapQuality, final LiftedAlignment... alignments)
    {
        return new SupplementaryRecord(recordIndex, mapQuality, List.of(alignments));
    }

    private List<LiftedAlignment> pickedFor(final boolean forward, final SupplementaryRecord... records)
    {
        LiftedRead read = placement(CHR1, forward, READ_LEN, 1001, "94M57S", records);
        LiftedAlignment placement = new SupplementaryAlignmentResolver(defaultMerger(annotated()))
                .addMergedAlignments(read.liftedRecords(), read.readBases()).liftedAlignments().get(0);

        List<LiftedAlignment> picked = new ArrayList<>();
        for(int recordIndex = 1; recordIndex < read.liftedRecords().size(); ++recordIndex)
        {
            picked.add(placement.supplementaryPicks().get(recordIndex).alignment());
        }
        return picked;
    }

    private record LiftedRead(byte[] readBases, List<LiftedRecord> liftedRecords)
    {
    }

    private record SupplementaryRecord(int recordIndex, int mapQuality, List<LiftedAlignment> alignments)
    {
    }
}
