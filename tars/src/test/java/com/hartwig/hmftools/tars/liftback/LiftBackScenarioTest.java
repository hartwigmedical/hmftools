package com.hartwig.hmftools.tars.liftback;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.tars.liftback.LiftBackScenario.ReadRole.PRIMARY;
import static com.hartwig.hmftools.tars.liftback.LiftBackScenario.ReadRole.SUPPLEMENTARY;
import static com.hartwig.hmftools.tars.liftback.LiftBackScenario.mate;
import static com.hartwig.hmftools.tars.liftback.LiftBackScenario.primary;
import static com.hartwig.hmftools.tars.liftback.LiftBackScenario.supp;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.TX_CONTIG;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.threeExonContig;

import com.hartwig.hmftools.tars.liftback.TarsTestFixtures.TestGenome;

import org.junit.Test;

// Full-pipeline scenarios from placement construction through BAM emission.
public class LiftBackScenarioTest
{
    private static TestGenome scenarioGenome()
    {
        return new TestGenome().with(CHR_1, 2000, 'A')
                .set(CHR_1, 200, "GT").set(CHR_1, 298, "AG")
                .set(CHR_1, 400, "GT").set(CHR_1, 498, "AG");
    }

    private static LiftBackScenario scenario()
    {
        return LiftBackScenario.create()
                .contig(threeExonContig())
                .genome(scenarioGenome())
                .annotatedIntron(CHR_1, 200, 299)
                .annotatedIntron(CHR_1, 400, 499);
    }

    @Test
    public void testSupplementarySaTagRewrittenToGenomicCoords()
    {
        // the primary has no terminal soft clip so the supplementary is not merged in; both keep a tx-contig SA to rewrite.
        scenario()
                .read(primary("frag8", TX_CONTIG, 51, "100M").sa(TX_CONTIG + ",197,+,50M,60,0;").bases("A".repeat(100)))
                .read(supp("frag8", TX_CONTIG, 197, "50M").sa(TX_CONTIG + ",51,+,100M,60,0;").bases("A".repeat(50)))
                .read(mate("frag8", CHR_1, 600, "50M").bases("A".repeat(50)))
                .run()
                .assertTag("frag8", PRIMARY, "SA", CHR_1 + ",396,+,4M100N46M,60,0")
                .assertTag("frag8", SUPPLEMENTARY, "SA", CHR_1 + ",150,+,50M100N50M,60,0")
                .assertSuppCount("frag8", 1)
                .assertEmittedCount(3)
                .assertLifted("frag8", SUPPLEMENTARY, CHR_1, 396, "4M100N46M")
                .assertMate("frag8", PRIMARY, CHR_1, 600)
                .assertMate("frag8", SUPPLEMENTARY, CHR_1, 600);
    }

    @Test
    public void testTerminalSoftclipIsPreserved()
    {
        // TARS does not opportunistically turn a terminal soft clip into matches.
        // Liftback preserves a terminal soft clip unless an overhang collapse or supplementary merge changes it.
        scenario()
                .read(primary("genomic", CHR_1, 1000, "50M10S").bases("A".repeat(60)))
                .read(mate("genomic", CHR_1, 1500, "50M").bases("A".repeat(50)))
                .read(primary("transcript", TX_CONTIG, 1, "40M10S").bases("A".repeat(50)))
                .read(mate("transcript", CHR_1, 1500, "50M").bases("A".repeat(50)))
                .run()
                .assertLifted("genomic", PRIMARY, CHR_1, 1000, "50M10S")
                .assertLifted("transcript", PRIMARY, CHR_1, 100, "40M10S");
    }

    @Test
    public void testSupplementaryCanMergeWithXaPlacementBeforePrimaryChoice()
    {
        // the supported splice is the primary's XA placement plus the supplementary, not the primary placement.
        scenario()
                .read(primary("frag7", CHR_1, 900, "50M50S").mapQuality(0)
                        .xa(CHR_1 + ",+150,50M50S,0")
                        .sa(CHR_1 + ",300,+,50S50M,0,0;")
                        .bases("A".repeat(100)))
                .read(supp("frag7", CHR_1, 300, "50S50M").mapQuality(0)
                        .sa(CHR_1 + ",900,+,50M50S,0,0;")
                        .bases("A".repeat(100)))
                .read(mate("frag7", CHR_1, 400, "50M").bases("A".repeat(50)))
                .run()
                .assertLifted("frag7", PRIMARY, CHR_1, 150, "50M100N50M")
                .assertSuppCount("frag7", 0)
                .assertMapQuality("frag7", PRIMARY, 0)
                .assertXa("frag7", PRIMARY, CHR_1 + ",+900,50M50S,0;");
    }
}
