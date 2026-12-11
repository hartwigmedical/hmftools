package com.hartwig.hmftools.tars.liftback.merge;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;

import java.util.List;

import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.common.test.MockRefGenome;
import com.hartwig.hmftools.tars.common.ContigEntry;
import com.hartwig.hmftools.tars.liftback.EnsemblAnnotationIndex;
import com.hartwig.hmftools.tars.liftback.merge.SpliceJunctions.Tier;

import org.junit.Test;

public class SpliceJunctionsTest
{
    private static final String REF_BASES = "A".repeat(499) + "gt" + "A".repeat(96) + "ag" + "A".repeat(101);

    private final SpliceJunctions mSpliceJunctions;

    public SpliceJunctionsTest()
    {
        MockRefGenome refGenome = new MockRefGenome(true);
        refGenome.RefGenomeMap.put(CHR_1, REF_BASES);
        refGenome.ChromosomeLengths.put(CHR_1, REF_BASES.length());

        ContigEntry reverseStrandTranscript = ContigEntry.annotationOnly(
                "g", "gn", "tn", CHR_1, -1, List.of(new BaseRegion(100, 199), new BaseRegion(300, 399)));
        mSpliceJunctions = new SpliceJunctions(EnsemblAnnotationIndex.fromContigEntries(List.of(reverseStrandTranscript)), refGenome);
    }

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
    public void testIntronTierAndStrand()
    {
        assertEquals(Tier.ANNOTATED, mSpliceJunctions.tier(new ChrBaseRegion(CHR_1, 200, 299)));

        ChrBaseRegion lowerCaseMotifIntron = new ChrBaseRegion(CHR_1, 500, 599);
        assertEquals(Tier.CANONICAL, mSpliceJunctions.tier(lowerCaseMotifIntron));
        assertEquals(Orientation.FORWARD, mSpliceJunctions.strand(lowerCaseMotifIntron));
    }

    @Test
    public void testSpliceStrandComesFromTheAnnotatedTranscriptStrand()
    {
        assertEquals(Orientation.REVERSE, mSpliceJunctions.spliceStrand(CHR_1, 150, "50M100N50M"));

        // no N gap, so no junction to take a strand from
        assertNull(mSpliceJunctions.spliceStrand(CHR_1, 150, "100M"));

        // an N gap that is not an annotated junction, with no ref bases to fall back on
        assertNull(mSpliceJunctions.spliceStrand(CHR_1, 150, "50M150N50M"));

        String annotatedReverseThenForwardMotif = "50M100N200M100N50M";
        assertNull(mSpliceJunctions.spliceStrand(CHR_1, 150, annotatedReverseThenForwardMotif));
    }
}
