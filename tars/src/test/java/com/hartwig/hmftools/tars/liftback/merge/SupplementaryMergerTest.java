package com.hartwig.hmftools.tars.liftback.merge;

import static com.hartwig.hmftools.common.bam.CigarUtils.cigarFromStr;
import static com.hartwig.hmftools.common.genome.region.Orientation.FORWARD;
import static com.hartwig.hmftools.common.genome.region.Orientation.REVERSE;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_2;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.createSamRecordUnpaired;
import static com.hartwig.hmftools.tars.common.TarsConstants.MAX_IMPLIED_INTRON_LENGTH;
import static com.hartwig.hmftools.tars.common.TarsConstants.MIN_IMPLIED_INTRON_LENGTH;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;

import java.util.ArrayList;
import java.util.List;

import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.common.test.MockRefGenome;
import com.hartwig.hmftools.tars.common.ContigEntry;
import com.hartwig.hmftools.tars.liftback.EnsemblAnnotationIndex;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;

import org.jetbrains.annotations.Nullable;
import org.junit.Test;

import htsjdk.samtools.SAMRecord;

public class SupplementaryMergerTest
{
    private static final String REF_BASES = "A".repeat(4000);

    @Test
    public void testMergeJoinsSoftClipToSupplementary()
    {
        SupplementaryMerger merger = merger(REF_BASES);

        LiftedAlignment rightExtend = merge(
                merger, new LiftedAlignment(CHR_1, 1001, "94M57S", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 1500, "94S57M", 0, false, true, null)));
        assertNotNull(rightExtend);
        assertEquals("94M405N57M", rightExtend.liftedCigar());
        assertEquals(1001, rightExtend.liftedPosition().Position);
        assertEquals(List.of(1), rightExtend.mergedSupplementaryIndices());
        assertEquals(List.of(new ChrBaseRegion(CHR_1, 1095, 1499)), rightExtend.mergedSupplementaryIntrons());

        LiftedAlignment leftExtend = merge(
                merger, new LiftedAlignment(CHR_1, 1500, "57S94M", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 1001, "57M94S", 0, false, true, null)));
        assertNotNull(leftExtend);
        assertEquals("57M442N94M", leftExtend.liftedCigar());
        assertEquals(1001, leftExtend.liftedPosition().Position);

        LiftedAlignment primaryWithIntron = merge(
                merger, new LiftedAlignment(CHR_1, 1000, "50M200N40M61S", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 1500, "90S61M", 0, false, true, null)));
        assertNotNull(primaryWithIntron);
        assertEquals("50M200N40M210N61M", primaryWithIntron.liftedCigar());

        LiftedAlignment shortPrimaryAnchor = merge(
                merger, new LiftedAlignment(CHR_1, 1000, "2M149S", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 1100, "2S149M", 0, false, true, null)));
        assertNotNull(shortPrimaryAnchor);
        assertEquals("2M98N149M", shortPrimaryAnchor.liftedCigar());

        LiftedAlignment shortSupplementaryAnchor = merge(
                merger, new LiftedAlignment(CHR_1, 1000, "49M1S", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 1100, "49S1M", 0, false, true, null)));
        assertNotNull(shortSupplementaryAnchor);
        assertEquals("49M51N1M", shortSupplementaryAnchor.liftedCigar());

        LiftedAlignment bothClippedRightExtend = merge(
                merger, new LiftedAlignment(CHR_1, 1001, "5S90M56S", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 1500, "95S56M", 0, false, true, null)));
        assertNotNull(bothClippedRightExtend);
        assertEquals("5S90M409N56M", bothClippedRightExtend.liftedCigar());
        assertEquals(1001, bothClippedRightExtend.liftedPosition().Position);

        LiftedAlignment bothClippedLeftExtend = merge(
                merger, new LiftedAlignment(CHR_1, 1001, "5S90M56S", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 500, "5M146S", 0, false, true, null)));
        assertNotNull(bothClippedLeftExtend);
        assertEquals("5M496N90M56S", bothClippedLeftExtend.liftedCigar());
        assertEquals(500, bothClippedLeftExtend.liftedPosition().Position);

        LiftedAlignment bothClippedBothExtend = merge(
                merger, new LiftedAlignment(CHR_1, 1001, "5S90M56S", 0, false, true, null),
                supplementary(20, new LiftedAlignment(CHR_1, 1500, "95S56M", 0, false, true, null)),
                supplementary(40, new LiftedAlignment(CHR_1, 500, "5M146S", 0, false, true, null)));
        assertNotNull(bothClippedBothExtend);
        assertEquals("5M496N90M409N56M", bothClippedBothExtend.liftedCigar());
        assertEquals(500, bothClippedBothExtend.liftedPosition().Position);
        assertEquals(List.of(2, 1), bothClippedBothExtend.mergedSupplementaryIndices());
        assertEquals(40, bothClippedBothExtend.mergedSupplementaryMapQuality());
    }

    @Test
    public void testMergePicksOneSupplementaryPerSoftClip()
    {
        SupplementaryMerger merger = merger(REF_BASES);

        LiftedAlignment nextSupplementaryOnly = merge(
                merger, new LiftedAlignment(CHR_1, 1000, "50M101S", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 2000, "50S60M41S", 0, false, true, null)),
                supplementary(60, new LiftedAlignment(CHR_1, 3000, "110S41M", 0, false, true, null)));
        assertNotNull(nextSupplementaryOnly);
        assertEquals("50M950N60M41S", nextSupplementaryOnly.liftedCigar());
        assertEquals(List.of(1), nextSupplementaryOnly.mergedSupplementaryIndices());
        assertEquals(List.of(new ChrBaseRegion(CHR_1, 1050, 1999)), nextSupplementaryOnly.mergedSupplementaryIntrons());

        LiftedAlignment alternateOfPickedSupplementaryNotUsed = merge(
                merger, new LiftedAlignment(CHR_1, 1001, "5S90M56S", 0, false, true, null),
                supplementary(
                        60, new LiftedAlignment(CHR_1, 1500, "95S56M", 0, false, true, null),
                        new LiftedAlignment(CHR_1, 500, "5M146S", 0, false, true, null)));
        assertNotNull(alternateOfPickedSupplementaryNotUsed);
        assertEquals("5S90M409N56M", alternateOfPickedSupplementaryNotUsed.liftedCigar());
        assertEquals(List.of(1), alternateOfPickedSupplementaryNotUsed.mergedSupplementaryIndices());

        assertNull(merge(
                merger, new LiftedAlignment(CHR_1, 1001, "94M57S", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 1500, "94S57M", 0, false, true, null)),
                supplementary(60, new LiftedAlignment(CHR_1, 1800, "94S57M", 0, false, true, null))));
    }

    @Test
    public void testJunctionPlacedInOverlap()
    {
        LiftedAlignment annotatedAtPrimaryEnd = merge(
                merger(REF_BASES, new ChrBaseRegion(CHR_1, 1095, 1503)),
                new LiftedAlignment(CHR_1, 1001, "94M57S", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 1500, "90S61M", 0, false, true, null)));
        assertNotNull(annotatedAtPrimaryEnd);
        assertEquals("94M409N57M", annotatedAtPrimaryEnd.liftedCigar());
        assertEquals(List.of(new ChrBaseRegion(CHR_1, 1095, 1503)), annotatedAtPrimaryEnd.mergedSupplementaryIntrons());

        LiftedAlignment annotatedAtSupplementaryEnd = merge(
                merger(REF_BASES, new ChrBaseRegion(CHR_1, 1092, 1497)),
                new LiftedAlignment(CHR_1, 1000, "94M57S", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 1498, "92S59M", 0, false, true, null)));
        assertNotNull(annotatedAtSupplementaryEnd);
        assertEquals("92M406N59M", annotatedAtSupplementaryEnd.liftedCigar());

        LiftedAlignment seededPickAmongAnnotated = merge(
                merger(REF_BASES, new ChrBaseRegion(CHR_1, 1095, 1499), new ChrBaseRegion(CHR_1, 1093, 1497)),
                new LiftedAlignment(CHR_1, 1001, "94M57S", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 1498, "92S59M", 0, false, true, null)));
        assertNotNull(seededPickAmongAnnotated);
        assertEquals("94M405N57M", seededPickAmongAnnotated.liftedCigar());

        LiftedAlignment annotatedInLeadingOverlap = merge(
                merger(REF_BASES, new ChrBaseRegion(CHR_1, 1692, 2857)),
                new LiftedAlignment(CHR_1, 2856, "59S92M", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 1631, "61M90S", 0, false, true, null)));
        assertNotNull(annotatedInLeadingOverlap);
        assertEquals("61M1166N90M", annotatedInLeadingOverlap.liftedCigar());
        assertEquals(1631, annotatedInLeadingOverlap.liftedPosition().Position);

        LiftedAlignment midpoint = merge(
                merger(REF_BASES), new LiftedAlignment(CHR_1, 1001, "94M57S", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 1500, "92S59M", 0, false, true, null)));
        assertNotNull(midpoint);
        assertEquals("93M407N58M", midpoint.liftedCigar());
        assertNull(midpoint.transcriptStrand());

        assertNull(merge(
                merger(REF_BASES), new LiftedAlignment(CHR_1, 1000, "40M10D2M58S", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 2000, "38S62M", 0, false, true, null))));
    }

    @Test
    public void testJunctionPlacedAtSpliceMotif()
    {
        LiftedAlignment primary = new LiftedAlignment(CHR_1, 1001, "94M57S", 0, false, true, null);
        LiftedRecord supplementary = supplementary(60, new LiftedAlignment(CHR_1, 1498, "92S59M", 0, false, true, null));
        String motifAt1093To1497 = "N".repeat(1092) + "GT" + "N".repeat(401) + "AG" + "N".repeat(2503);

        LiftedAlignment canonical = merge(merger(motifAt1093To1497), primary, supplementary);
        assertNotNull(canonical);
        assertEquals("92M405N59M", canonical.liftedCigar());
        assertEquals(List.of(new ChrBaseRegion(CHR_1, 1093, 1497)), canonical.mergedSupplementaryIntrons());
        assertEquals(FORWARD, canonical.transcriptStrand());

        String reverseMotifAt1093To1497 = "N".repeat(1092) + "CT" + "N".repeat(401) + "AC" + "N".repeat(2503);
        LiftedAlignment reverseCanonical = merge(merger(reverseMotifAt1093To1497), primary, supplementary);
        assertNotNull(reverseCanonical);
        assertEquals("92M405N59M", reverseCanonical.liftedCigar());
        assertEquals(REVERSE, reverseCanonical.transcriptStrand());

        LiftedAlignment annotatedOverMotif = merge(
                merger(motifAt1093To1497, new ChrBaseRegion(CHR_1, 1095, 1499)), primary, supplementary);
        assertNotNull(annotatedOverMotif);
        assertEquals("94M405N57M", annotatedOverMotif.liftedCigar());
        assertEquals(List.of(new ChrBaseRegion(CHR_1, 1095, 1499)), annotatedOverMotif.mergedSupplementaryIntrons());

        String semiCanonicalAt1095To1499 = "N".repeat(1092) + "GTGC" + "N".repeat(399) + "AGAG" + "N".repeat(2501);
        LiftedAlignment canonicalOverSemiCanonical = merge(merger(semiCanonicalAt1095To1499), primary, supplementary);
        assertNotNull(canonicalOverSemiCanonical);
        assertEquals("92M405N59M", canonicalOverSemiCanonical.liftedCigar());
        assertEquals(List.of(new ChrBaseRegion(CHR_1, 1093, 1497)), canonicalOverSemiCanonical.mergedSupplementaryIntrons());
    }

    @Test
    public void testSupplementaryThatCannotContinueTheSoftClipIsNotMerged()
    {
        SupplementaryMerger merger = merger(REF_BASES);
        LiftedAlignment primary = new LiftedAlignment(CHR_1, 1001, "94M57S", 0, false, true, null);

        LiftedAlignment noSoftClip = new LiftedAlignment(CHR_1, 1000, "151M", 0, false, true, null);
        assertNull(merge(merger, noSoftClip, supplementary(60, new LiftedAlignment(CHR_1, 2000, "90S61M", 0, false, true, null))));

        LiftedAlignment otherChromosome = new LiftedAlignment(CHR_2, 1500, "90S61M", 0, false, true, null);
        assertNull(merge(merger, primary, supplementary(60, otherChromosome)));

        LiftedAlignment oppositeStrand = new LiftedAlignment(CHR_1, 1500, "90S61M", 0, false, false, null);
        assertNull(merge(merger, primary, supplementary(60, oppositeStrand)));

        LiftedAlignment intronTooShort = new LiftedAlignment(CHR_1, 1101, "94S57M", 0, false, true, null);
        assertNull(merge(merger, primary, supplementary(60, intronTooShort)));

        LiftedAlignment intronTooLong = new LiftedAlignment(CHR_1, 2_001_096, "94S57M", 0, false, true, null);
        assertNull(merge(merger, primary, supplementary(60, intronTooLong)));

        LiftedAlignment indelBesideSoftClip = new LiftedAlignment(CHR_1, 1000, "90M4I57S", 0, false, true, null);
        assertNull(merge(merger, indelBesideSoftClip, supplementary(60, new LiftedAlignment(CHR_1, 1200, "94S57M", 0, false, true, null))));

        LiftedAlignment overlapAboveMaximum = new LiftedAlignment(CHR_1, 1500, "88S63M", 0, false, true, null);
        assertNull(merge(merger, primary, supplementary(60, overlapAboveMaximum)));

        LiftedAlignment readBasesUncovered = new LiftedAlignment(CHR_1, 1500, "110S41M", 0, false, true, null);
        assertNull(merge(merger, primary, supplementary(60, readBasesUncovered)));

        LiftedAlignment startsInsidePrimary = new LiftedAlignment(CHR_1, 1080, "94S57M", 0, false, true, null);
        assertNull(merge(merger, primary, supplementary(60, startsInsidePrimary)));

        LiftedAlignment clippedOnSameSide = new LiftedAlignment(CHR_1, 1200, "61M90S", 0, false, true, null);
        assertNull(merge(merger, primary, supplementary(60, clippedOnSameSide)));
    }

    @Test
    public void testSplicedSupplementaryCutAtIntron()
    {
        SupplementaryMerger merger = merger(REF_BASES);

        LiftedAlignment beforePrimary = merge(
                merger, new LiftedAlignment(CHR_1, 2000, "57S94M", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 1000, "57M943N94M", 0, false, true, null)));
        assertNotNull(beforePrimary);
        assertEquals("57M943N94M", beforePrimary.liftedCigar());
        assertEquals(1000, beforePrimary.liftedPosition().Position);
        assertEquals(List.of(new ChrBaseRegion(CHR_1, 1057, 1999)), beforePrimary.mergedSupplementaryIntrons());

        LiftedAlignment pastPrimary = merge(
                merger, new LiftedAlignment(CHR_1, 1000, "94M57S", 0, false, true, null),
                supplementary(60, new LiftedAlignment(CHR_1, 1000, "94M943N57M", 0, false, true, null)));
        assertNotNull(pastPrimary);
        assertEquals("94M943N57M", pastPrimary.liftedCigar());
        assertEquals(1000, pastPrimary.liftedPosition().Position);
        assertEquals(List.of(new ChrBaseRegion(CHR_1, 1094, 2036)), pastPrimary.mergedSupplementaryIntrons());
    }

    private static SupplementaryMerger merger(final String refBases, final ChrBaseRegion... annotatedIntrons)
    {
        MockRefGenome refGenome = new MockRefGenome(true);
        refGenome.RefGenomeMap.put(CHR_1, refBases);
        refGenome.ChromosomeLengths.put(CHR_1, refBases.length());

        List<ContigEntry> transcripts = new ArrayList<>();
        for(ChrBaseRegion intron : annotatedIntrons)
        {
            List<BaseRegion> exons = List.of(
                    new BaseRegion(intron.start() - 10, intron.start() - 1), new BaseRegion(intron.end() + 1, intron.end() + 10));
            transcripts.add(ContigEntry.annotationOnly("g", "gn", "tn", intron.Chromosome, 1, exons));
        }

        return new SupplementaryMerger(
                EnsemblAnnotationIndex.fromContigEntries(transcripts), refGenome, MIN_IMPLIED_INTRON_LENGTH, MAX_IMPLIED_INTRON_LENGTH);
    }

    private static LiftedRecord supplementary(final int mapQuality, final LiftedAlignment... alignments)
    {
        LiftedAlignment main = alignments[0];
        SAMRecord record = createSamRecordUnpaired(
                "READ_01", main.liftedPosition().Chromosome, main.liftedPosition().Position,
                "A".repeat(cigarFromStr(main.liftedCigar()).getReadLength()), main.liftedCigar(), !main.forwardStrand(), true, null);
        return new LiftedRecord(record, mapQuality, 0, List.of(alignments));
    }

    @Nullable
    private static LiftedAlignment merge(
            final SupplementaryMerger merger, final LiftedAlignment primary, final LiftedRecord... supplementaries)
    {
        SAMRecord record = createSamRecordUnpaired(
                "READ_01", primary.liftedPosition().Chromosome, primary.liftedPosition().Position,
                "A".repeat(cigarFromStr(primary.liftedCigar()).getReadLength()), primary.liftedCigar(), !primary.forwardStrand(),
                false, null);

        List<LiftedRecord> liftedRecords = new ArrayList<>();
        liftedRecords.add(new LiftedRecord(record, 60, 0, List.of(primary)));
        liftedRecords.addAll(List.of(supplementaries));
        new SupplementaryAlignmentResolver(merger).resolveSupplementaries(liftedRecords);

        List<LiftedAlignment> placements = liftedRecords.get(0).liftedAlignments();
        return placements.size() > 1 ? placements.get(1) : null;
    }
}
