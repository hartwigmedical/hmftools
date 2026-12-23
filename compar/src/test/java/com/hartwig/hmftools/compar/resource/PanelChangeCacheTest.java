package com.hartwig.hmftools.compar.resource;

import static com.hartwig.hmftools.common.utils.file.FileWriterUtils.OUTPUT_DIR;
import static com.hartwig.hmftools.compar.common.CategoryType.DISRUPTION;
import static com.hartwig.hmftools.compar.common.CategoryType.GERMLINE_SV;
import static com.hartwig.hmftools.compar.common.MismatchType.NEW_ONLY;
import static com.hartwig.hmftools.compar.common.MismatchType.OLD_ONLY;
import static com.hartwig.hmftools.compar.common.MismatchType.VALUE;
import static com.hartwig.hmftools.compar.resource.ResourceComparConfig.NEW_RESOURCES_DIR;
import static com.hartwig.hmftools.compar.resource.ResourceComparConfig.OLD_RESOURCES_DIR;
import static com.hartwig.hmftools.compar.resource.ResourceTestUtils.tsv;
import static com.hartwig.hmftools.compar.resource.ResourceTestUtils.writeFile;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.io.IOException;
import java.util.List;

import com.hartwig.hmftools.common.utils.config.ConfigBuilder;
import com.hartwig.hmftools.compar.common.CategoryType;
import com.hartwig.hmftools.compar.common.Mismatch;
import com.hartwig.hmftools.compar.linx.DisruptionData;
import com.hartwig.hmftools.compar.linx.FusionData;
import com.hartwig.hmftools.compar.linx.TestBreakendDataBuilder;
import com.hartwig.hmftools.compar.linx.TestDisruptionDataBuilder;
import com.hartwig.hmftools.compar.linx.TestFusionDataBuilder;
import com.hartwig.hmftools.compar.mutation.SomaticVariantData;
import com.hartwig.hmftools.compar.mutation.TestSomaticVariantDataBuilder;
import com.hartwig.hmftools.compar.purple.GermlineAmpDelData;
import com.hartwig.hmftools.compar.purple.TestGermlineAmpDelDataBuilder;

import org.junit.Before;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

public class PanelChangeCacheTest
{
    @Rule
    public TemporaryFolder temp = new TemporaryFolder();

    private PanelChangeCache mPanelChanges;

    private static final String PANEL_HEADER = tsv(
            "gene", "reportGermlineDeletion", "reportGermlineAmplification", "reportDisruption", "reportGermlineDisruption",
            "reportMissense", "reportNonsense", "reportSplice", "reportSomaticHotspot");

    private static final String FUSION_HEADER = "Type,FiveGene,ThreeGene,CancerTypes,PubMedId,"
            + "KnownExonTranscript,KnownExonUpRange,KnownExonDownRange,HighImpactPromiscuous,Overrides";

    @Before
    public void setUp() throws IOException
    {
        File oldDir = temp.newFolder("old");
        File newDir = temp.newFolder("new");
        File outputDir = temp.newFolder("output");

        writeFile(
                oldDir, "DriverGenePanel.38.tsv", PANEL_HEADER,
                tsv("ATM", "ANY", "false", "true", "ANY", "true", "true", "true", "true"),
                tsv("BRAF", "ANY", "false", "true", "ANY", "true", "true", "true", "true"),
                tsv("BRCA2", "ANY", "false", "true", "ANY", "true", "true", "true", "true"),
                tsv("KRAS", "ANY", "false", "true", "ANY", "true", "true", "true", "true"));

        writeFile(
                newDir, "DriverGenePanel.38.tsv", PANEL_HEADER,
                tsv("ATM", "ANY", "false", "false", "NONE", "true", "false", "true", "true"),
                tsv("BRAF", "NONE", "false", "true", "ANY", "false", "true", "true", "false"),
                tsv("BRCA2", "ANY", "true", "true", "ANY", "true", "true", "true", "true"),
                tsv("TP53", "ANY", "false", "true", "ANY", "true", "true", "true", "true"));

        writeFile(
                oldDir, "known_fusion_data.38.csv", FUSION_HEADER,
                "KNOWN_PAIR,TMPRSS2,ERG,Prostate,1,,,,,", "PROMISCUOUS_3,,BRAF,Skin,1,,,,FALSE,", "IG_KNOWN_PAIR,IGH,BCL2,Lymphoma,1,,,,,",
                "PROMISCUOUS_5,FGFR3,,Bladder,1,,,,,");

        writeFile(
                newDir, "known_fusion_data.38.csv", FUSION_HEADER,
                "KNOWN_PAIR,TMPRSS2,ERG,Prostate;Other,2,,,,,", "PROMISCUOUS_3,,BRAF,Skin,1,,,,TRUE,",
                "ENHANCER_KNOWN_PAIR,IGH,BCL2,Lymphoma,1,,,,,");

        writeFile(
                oldDir, "driver_genes.tso500.38.tsv", PANEL_HEADER,
                tsv("PTEN", "ANY", "false", "true", "ANY", "true", "true", "true", "true"));
        writeFile(
                newDir, "driver_genes.tso500.38.tsv", PANEL_HEADER,
                tsv("PTEN", "NONE", "false", "true", "ANY", "true", "true", "true", "true"));

        ConfigBuilder configBuilder = new ConfigBuilder("Compar");
        ResourceComparConfig.addConfig(configBuilder);
        configBuilder.setValue(OLD_RESOURCES_DIR, oldDir.getPath());
        configBuilder.setValue(NEW_RESOURCES_DIR, newDir.getPath());
        configBuilder.setValue(OUTPUT_DIR, outputDir.getPath());
        ResourceCompar resourceCompar = new ResourceCompar(configBuilder);
        mPanelChanges = new PanelChangeCache();
        assertTrue(resourceCompar.run(mPanelChanges));
    }

    @Test
    public void changedPanelFieldExplainsReportabilityChange()
    {
        Mismatch deletion = new Mismatch(
                ampDel("BRAF", true), ampDel("BRAF", false), VALUE, List.of("Reported(REPORTED/NONE)", "TumorCopyNumber(0.00/0.50)"));

        assertEquals("PANEL_DEFN: reportGermlineDeletion=NONE", mPanelChanges.suggestedComment(deletion));

        Mismatch amplification = new Mismatch(null, ampDel("BRCA2", true), NEW_ONLY, List.of());
        assertEquals("PANEL_DEFN: reportGermlineAmplification=true", mPanelChanges.suggestedComment(amplification));
    }

    @Test
    public void addedAndRemovedGenesExplainReportabilityChange()
    {
        Mismatch added = new Mismatch(null, ampDel("TP53", true), NEW_ONLY, List.of());
        assertEquals("PANEL_DEFN: Added", mPanelChanges.suggestedComment(added));

        Mismatch removed = new Mismatch(ampDel("KRAS", true), null, OLD_ONLY, List.of());
        assertEquals("PANEL_DEFN: Removed", mPanelChanges.suggestedComment(removed));
    }

    @Test
    public void noSuggestionWithoutMatchingPanelChange()
    {
        Mismatch sameReportability = new Mismatch(ampDel("BRAF", true), ampDel("BRAF", true), VALUE, List.of("TumorCopyNumber(0.00/0.50)"));
        assertNull(mPanelChanges.suggestedComment(sameReportability));

        Mismatch otherField = new Mismatch(null, ampDel("ATM", true), NEW_ONLY, List.of());
        assertNull(mPanelChanges.suggestedComment(otherField));

        Mismatch otherPanelFile = new Mismatch(null, ampDel("PTEN", true), NEW_ONLY, List.of());
        assertNull(mPanelChanges.suggestedComment(otherPanelFile));

        Mismatch notReported = new Mismatch(null, ampDel("TP53", false), NEW_ONLY, List.of());
        assertNull(mPanelChanges.suggestedComment(notReported));
    }

    @Test
    public void knownFusionDataChangeExplainsFusionReportabilityChange()
    {
        Mismatch promiscuous = new Mismatch(null, fusion("KIAA1549", "BRAF", "PROMISCUOUS_3", true), NEW_ONLY, List.of());
        assertEquals("PANEL_DEFN: HighImpactPromiscuous=true", mPanelChanges.suggestedComment(promiscuous));

        Mismatch removedType = new Mismatch(fusion("IGH", "BCL2", "IG_KNOWN_PAIR", true), null, OLD_ONLY, List.of());
        assertEquals("PANEL_DEFN: Removed", mPanelChanges.suggestedComment(removedType));

        Mismatch addedType = new Mismatch(null, fusion("IGH", "BCL2", "ENHANCER_KNOWN_PAIR", true), NEW_ONLY, List.of());
        assertEquals("PANEL_DEFN: Added", mPanelChanges.suggestedComment(addedType));

        Mismatch bothPromiscuous = new Mismatch(null, fusion("FGFR3", "BRAF", "PROMISCUOUS_BOTH", true), NEW_ONLY, List.of());
        assertEquals("PANEL_DEFN: Removed, HighImpactPromiscuous=true", mPanelChanges.suggestedComment(bothPromiscuous));
    }

    @Test
    public void knownFusionChangeOutsideReportingFieldsGivesNoSuggestion()
    {
        Mismatch knownPair = new Mismatch(
                fusion("TMPRSS2", "ERG", "KNOWN_PAIR", true), fusion("TMPRSS2", "ERG", "KNOWN_PAIR", false), VALUE,
                List.of("Reported(true/false)"));

        assertNull(mPanelChanges.suggestedComment(knownPair));
    }

    @Test
    public void disruptionPanelChangeExplainsReportabilityChange()
    {
        Mismatch somatic = new Mismatch(
                disruption(DISRUPTION, "ATM", true), disruption(DISRUPTION, "ATM", false), VALUE, List.of("Reported(true/false)"));

        assertEquals("PANEL_DEFN: reportDisruption=false", mPanelChanges.suggestedComment(somatic));

        Mismatch germline = new Mismatch(disruption(GERMLINE_SV, "ATM", true), null, OLD_ONLY, List.of());
        assertEquals("PANEL_DEFN: reportGermlineDisruption=NONE", mPanelChanges.suggestedComment(germline));

        Mismatch added = new Mismatch(null, disruption(GERMLINE_SV, "TP53", true), NEW_ONLY, List.of());
        assertEquals("PANEL_DEFN: Added", mPanelChanges.suggestedComment(added));

        Mismatch otherField = new Mismatch(null, disruption(DISRUPTION, "BRCA2", true), NEW_ONLY, List.of());
        assertNull(mPanelChanges.suggestedComment(otherField));
    }

    @Test
    public void somaticVariantPanelChangeExplainsReportabilityChange()
    {
        Mismatch oneField = new Mismatch(variant("ATM", true), variant("ATM", false), VALUE, List.of("Reported(true/false)"));
        assertEquals("PANEL_DEFN: reportNonsense=false", mPanelChanges.suggestedComment(oneField));

        Mismatch twoFields = new Mismatch(variant("BRAF", true), null, OLD_ONLY, List.of());
        assertEquals("PANEL_DEFN: reportMissense=false, reportSomaticHotspot=false", mPanelChanges.suggestedComment(twoFields));

        Mismatch added = new Mismatch(null, variant("TP53", true), NEW_ONLY, List.of());
        assertEquals("PANEL_DEFN: Added", mPanelChanges.suggestedComment(added));
    }

    private static SomaticVariantData variant(final String gene, final boolean reported)
    {
        return TestSomaticVariantDataBuilder.BUILDER.create(b ->
        {
            b.gene = gene;
            b.reported = reported;
        });
    }

    private static DisruptionData disruption(final CategoryType category, final String gene, final boolean reported)
    {
        return TestDisruptionDataBuilder.BUILDER.create(b ->
        {
            b.subCategory = category;
            b.geneName = gene;
            b.breakends = List.of(TestBreakendDataBuilder.BUILDER.create(x -> x.reportedDisruption = reported));
        });
    }

    private static FusionData fusion(final String geneUp, final String geneDown, final String reportedType, final boolean reported)
    {
        return TestFusionDataBuilder.BUILDER.create(b ->
        {
            b.fusionName = geneUp + "_" + geneDown;
            b.geneUp = geneUp;
            b.geneDown = geneDown;
            b.reportedType = reportedType;
            b.reported = reported;
        });
    }

    private static GermlineAmpDelData ampDel(final String gene, final boolean reported)
    {
        return TestGermlineAmpDelDataBuilder.BUILDER.create(b ->
        {
            b.gene = gene;
            b.reported = reported;
        });
    }
}
