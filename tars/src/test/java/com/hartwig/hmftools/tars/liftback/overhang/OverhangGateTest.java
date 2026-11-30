package com.hartwig.hmftools.tars.liftback.overhang;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.bases;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.primaryRecord;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.selfAlignment;

import static org.junit.Assert.assertEquals;


import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.TarsTestFixtures.TestGenome;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

// README Step 1: short terminal overhangs (<= 12M) are scored against the reference. With one junction and a soft clip,
// keep only if overhang AS > 5. With multiple junctions, keep if AS > 0; otherwise collapse only when read-through
// scores better. A single junction with no soft clip is left alone.
public class OverhangGateTest
{
    private static OverhangGate gate(final TestGenome genome)
    {
        return new OverhangGate(genome.asRefGenome());
    }

    private static TestGenome genome()
    {
        return new TestGenome().with(CHR_1, 5000, 'A');
    }

    private static SAMRecord readWithBases(final String readBases)
    {
        SAMRecord record = primaryRecord(CHR_1, 1, readBases.length() + "M");
        record.setReadBases(bases(readBases));
        return record;
    }

    @Test
    public void testSoftclipAdjacentJunctionCases()
    {
        OverhangGate gate = gate(genome().set(CHR_1, 121, "CCCCCC"));

        LiftedAlignment supported = gate.processOverhangGate(
                selfAlignment(CHR_1, 1, "20M100N6M4S"), readWithBases("C".repeat(30)));
        LiftedAlignment unsupported = gate(genome())
                .processOverhangGate(selfAlignment(CHR_1, 1000, "100M83N3M48S"), readWithBases("C".repeat(151)));
        LiftedAlignment longAnchor = gate(genome())
                .processOverhangGate(selfAlignment(CHR_1, 1, "20M100N15M4S"), readWithBases("C".repeat(39)));
        LiftedAlignment noSoftclip = gate(genome())
                .processOverhangGate(selfAlignment(CHR_1, 1, "20M100N4M"), readWithBases("C".repeat(24)));
        LiftedAlignment leading = gate(genome().set(CHR_1, 97, "CCCCCCCCC"))
                .processOverhangGate(selfAlignment(CHR_1, 1, "4S5M100N20M"), readWithBases("A".repeat(29)));

        // 6M scores above the soft-clip threshold, so the junction is kept.
        assertEquals("20M100N6M4S", supported.liftedCigar());

        // 3M is below the threshold, so the N folds into the terminal soft clip.
        assertEquals("100M51S", unsupported.liftedCigar());

        // Long terminal anchors are trusted without scoring.
        assertEquals("20M100N15M4S", longAnchor.liftedCigar());

        // A single junction with no adjacent soft clip is bwa's call and is left alone.
        assertEquals("20M100N4M", noSoftclip.liftedCigar());

        // Leading collapse moves the start to the inner exon and converts the overhang to soft clip.
        assertEquals("9S20M", leading.liftedCigar());
        assertEquals(106, leading.liftedPosition().Position);
    }

    @Test
    public void testMultiJunctionReadThroughCases()
    {
        LiftedAlignment positiveAnchor = gate(genome())
                .processOverhangGate(selfAlignment(CHR_1, 1, "20M50N5M60N4M"), readWithBases("A".repeat(29)));
        LiftedAlignment readThroughNotBetter = gate(genome())
                .processOverhangGate(selfAlignment(CHR_1, 1, "20M50N5M60N4M"), readWithBases("C".repeat(29)));
        LiftedAlignment readThroughBetter = gate(genome().set(CHR_1, 136, "CCCC"))
                .processOverhangGate(selfAlignment(CHR_1, 1, "20M50N5M60N4M"), readWithBases("A".repeat(29)));
        LiftedAlignment terminalKept = gate(genome())
                .processOverhangGate(selfAlignment(CHR_1, 1, "20M50N4M60N40M"), readWithBases("A".repeat(64)));
        LiftedAlignment softclipWithJunctions = gate(genome())
                .processOverhangGate(selfAlignment(CHR_1, 1, "4S3M50N20M60N20M"), readWithBases("A".repeat(47)));
        LiftedAlignment bothOverhangs = gate(genome().set(CHR_1, 101, "CCC").set(CHR_1, 144, "CCC"))
                .processOverhangGate(selfAlignment(CHR_1, 1, "3M100N40M200N3M"), readWithBases("CCC" + "A".repeat(40) + "CCC"));

        // Positive terminal-anchor score keeps a no-softclip multi-junction alignment.
        assertEquals("20M50N5M60N4M", positiveAnchor.liftedCigar());

        // If read-through is no better than the anchor, the junction is kept.
        assertEquals("20M50N5M60N4M", readThroughNotBetter.liftedCigar());

        // If read-through scores better, only the terminal N collapses.
        assertEquals("20M50N9M", readThroughBetter.liftedCigar());

        // Once the terminal junction is kept, interior junctions behind it are not scored.
        assertEquals("20M50N4M60N40M", terminalKept.liftedCigar());

        assertEquals("4S3M50N20M60N20M", softclipWithJunctions.liftedCigar());

        assertEquals("46M", bothOverhangs.liftedCigar());
        assertEquals(101, bothOverhangs.liftedPosition().Position);
    }
}
