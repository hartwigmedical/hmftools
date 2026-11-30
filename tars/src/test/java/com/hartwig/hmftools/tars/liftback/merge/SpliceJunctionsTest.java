package com.hartwig.hmftools.tars.liftback.merge;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.refGenome;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;

import java.util.List;

import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.tars.common.ContigEntry;
import com.hartwig.hmftools.tars.liftback.EnsemblAnnotationIndex;
import com.hartwig.hmftools.tars.liftback.merge.SpliceJunctions.Tier;

import org.junit.Test;

public class SpliceJunctionsTest
{
    @Test
    public void testClassifiesMotifTiers()
    {
        // Strand is unknown at scan time, so GT-AG and its reverse complement CT-AC both score canonical.
        assertEquals(Tier.CANONICAL, SpliceJunctions.motifTier("GT-AG"));
        assertEquals(Tier.CANONICAL, SpliceJunctions.motifTier("CT-AC"));

        assertEquals(Tier.SEMI_CANONICAL, SpliceJunctions.motifTier("GC-AG"));
        assertEquals(Tier.SEMI_CANONICAL, SpliceJunctions.motifTier("CT-GC"));
        assertEquals(Tier.SEMI_CANONICAL, SpliceJunctions.motifTier("AT-AC"));
        assertEquals(Tier.SEMI_CANONICAL, SpliceJunctions.motifTier("GT-AT"));

        // Both flanks must match: a canonical donor with a non-motif acceptor is NONE.
        assertEquals(Tier.NONE, SpliceJunctions.motifTier("AA-GG"));
        assertEquals(Tier.NONE, SpliceJunctions.motifTier("NN-NN"));
        assertEquals(Tier.NONE, SpliceJunctions.motifTier("GT-CC"));
        assertEquals(Tier.NONE, SpliceJunctions.motifTier("CC-AG"));
    }

    @Test
    public void testMotifStrandFollowsTheOrientedMotif()
    {
        assertEquals(Orientation.FORWARD, SpliceJunctions.motifStrand("GT-AG"));
        assertEquals(Orientation.REVERSE, SpliceJunctions.motifStrand("CT-AC"));
        assertNull(SpliceJunctions.motifStrand("AA-GG"));
    }

    @Test
    public void testLowerCaseReferenceMotif()
    {
        String refBases = "A".repeat(100) + "gt" + "A".repeat(96) + "ag" + "A".repeat(100);
        SpliceJunctions spliceJunctions = new SpliceJunctions(
                EnsemblAnnotationIndex.fromContigEntries(List.of()), refGenome(CHR_1, refBases));
        ChrBaseRegion intron = new ChrBaseRegion(CHR_1, 101, 200);

        assertEquals(Tier.CANONICAL, spliceJunctions.tier(intron));
        assertEquals(Orientation.FORWARD, spliceJunctions.strand(intron));
    }

    @Test
    public void testSpliceStrandComesFromTheAnnotatedTranscriptStrand()
    {
        SpliceJunctions spliceJunctions = new SpliceJunctions(reverseStrandTranscript(), refGenome(CHR_1, "A".repeat(500)));

        assertEquals(Orientation.REVERSE, spliceJunctions.spliceStrand(CHR_1, 150, "50M100N50M"));

        // no N gap, so no junction to take a strand from
        assertNull(spliceJunctions.spliceStrand(CHR_1, 150, "100M"));

        // an N gap that is not an annotated junction, with no ref bases to fall back on
        assertNull(spliceJunctions.spliceStrand(CHR_1, 150, "50M150N50M"));
    }

    private static EnsemblAnnotationIndex reverseStrandTranscript()
    {
        return EnsemblAnnotationIndex.fromContigEntries(List.of(
                ContigEntry.annotationOnly(
                        "g", "gn", "tn", CHR_1, -1,
                        List.of(new BaseRegion(100, 199), new BaseRegion(300, 399)))));
    }
}
