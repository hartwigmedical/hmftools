package com.hartwig.hmftools.compar.virus;

import static com.hartwig.hmftools.common.pipeline.PipelineToolDirectories.PIPELINE_FORMAT_CFG;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.VIRIDIAN_DIR_CFG;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.VIRUS_DIR_CFG;
import static com.hartwig.hmftools.common.utils.file.FileDelimiters.TSV_DELIM;
import static com.hartwig.hmftools.compar.common.CategoryType.VIRUS;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.utils.config.ConfigBuilder;
import com.hartwig.hmftools.common.viridian.ClonalityStatus;
import com.hartwig.hmftools.common.viridian.ReportQcStatus;
import com.hartwig.hmftools.common.viridian.VirusReport;
import com.hartwig.hmftools.common.viridian.VirusReportFile;
import com.hartwig.hmftools.common.virus.VirusType;
import com.hartwig.hmftools.common.virusbreakend.VirusBreakendQCStatus;
import com.hartwig.hmftools.common.virusinterpreter.AnnotatedVirusFile;
import com.hartwig.hmftools.common.virusinterpreter.ImmutableAnnotatedVirus;
import com.hartwig.hmftools.common.virusinterpreter.VirusLikelihoodType;
import com.hartwig.hmftools.compar.ComparConfig;
import com.hartwig.hmftools.compar.ComparableItem;
import com.hartwig.hmftools.compar.common.CommonUtils;
import com.hartwig.hmftools.compar.common.ExpectedCache;
import com.hartwig.hmftools.compar.common.ExpectedValue;
import com.hartwig.hmftools.compar.common.MatchLevel;
import com.hartwig.hmftools.compar.common.Mismatch;
import com.hartwig.hmftools.compar.common.MismatchType;
import com.hartwig.hmftools.compar.common.PipelineSourcePaths;
import com.hartwig.hmftools.compar.common.SourceData;
import com.hartwig.hmftools.compar.common.SourceType;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

public class VirusComparerTest
{
    @Rule
    public TemporaryFolder temp = new TemporaryFolder();

    private static final String SAMPLE_ID = "TEST_SAMPLE";
    private static final List<String> EXPECTED_KEYS = List.of("Human papillomavirus");

    private final VirusComparer mComparer = new VirusComparer(new ComparConfig(), Collections.emptyMap());

    @Test
    public void testLoadFromFileViridian() throws IOException
    {
        // OA v3.1, the default format, writes Viridian output to the viridian directory
        File sampleDir = temp.newFolder();
        writeViridian(new File(sampleDir, "viridian"));

        List<ComparableItem> items = mComparer.loadFromFile(SAMPLE_ID, null, samplePaths(sampleDir, Map.of()));

        assertEquals(EXPECTED_KEYS, items.stream().map(ComparableItem::key).toList());
    }

    @Test
    public void testLoadFromFileVirusInterpreter() throws IOException
    {
        // OA v3.0 writes VirusInterpreter output to the virusinterpreter directory
        File sampleDir = temp.newFolder();
        writeVirusInterpreter(new File(sampleDir, "virusinterpreter"));

        PipelineSourcePaths paths = samplePaths(sampleDir, Map.of(PIPELINE_FORMAT_CFG, "OA_V3_0"));
        List<ComparableItem> items = mComparer.loadFromFile(SAMPLE_ID, null, paths);

        assertEquals(EXPECTED_KEYS, items.stream().map(ComparableItem::key).toList());
    }

    @Test
    public void testLoadFromFileViridianDirWithVirusInterpreterData() throws IOException
    {
        // a configured Viridian directory is only read as Viridian output, so VirusInterpreter output is not loaded
        File sampleDir = temp.newFolder();
        writeVirusInterpreter(new File(sampleDir, "other"));

        PipelineSourcePaths paths = samplePaths(sampleDir, Map.of(VIRIDIAN_DIR_CFG, "other"));
        List<ComparableItem> items = mComparer.loadFromFile(SAMPLE_ID, null, paths);

        assertNull(items);
    }

    @Test
    public void testLoadFromFileVirusDirWithViridianData() throws IOException
    {
        // a configured virus directory is only read as VirusInterpreter output, so Viridian output there is not loaded
        File sampleDir = temp.newFolder();
        writeViridian(new File(sampleDir, "other"));

        PipelineSourcePaths paths = samplePaths(sampleDir, Map.of(VIRUS_DIR_CFG, "other"));
        List<ComparableItem> items = mComparer.loadFromFile(SAMPLE_ID, null, paths);

        assertNull(items);
    }

    @Test
    public void testExpectedVirusesAndAbsentOnes() throws IOException
    {
        File expectedFile = temp.newFile();
        Files.write(
                expectedFile.toPath(), List.of(
                        String.join(TSV_DELIM, "SampleId", "Category", "Key", "Status", "VirusName", "Remark"),
                        String.join(TSV_DELIM, SAMPLE_ID, "VIRUS", "Human papillomavirus", "Present", "Human papillomavirus type 16", "PCR"),
                        String.join(TSV_DELIM, SAMPLE_ID, "VIRUS", "Merkel cell polyomavirus", "Present", "N/A", ""),
                        String.join(TSV_DELIM, SAMPLE_ID, "VIRUS", "Human gammaherpesvirus 4", "Absent", "N/A", "EBER ISH negative"),
                        String.join(TSV_DELIM, SAMPLE_ID, "VIRUS", "Hepatitis B virus", "Absent", "N/A", "")));

        ExpectedCache expectedCache = new ExpectedCache();
        expectedCache.loadFiles(expectedFile.getAbsolutePath());

        ComparConfig config = new ComparConfig();
        config.Sources.set(0, SourceData.fromExpectedSource(SourceType.OLD, expectedCache, null));
        VirusComparer comparer = new VirusComparer(config, Collections.emptyMap());

        Map<String, List<ExpectedValue>> expectedValuesByKey = expectedCache.sampleExpectedEntries(SAMPLE_ID, VIRUS).stream()
                .collect(Collectors.groupingBy(x -> x.Key));
        List<ComparableItem> expectedItems = comparer.loadFromExpected(expectedValuesByKey);

        List<ComparableItem> newItems = Lists.newArrayList(
                viridianCall("Human papillomavirus type 16", "Human papillomavirus", VirusType.HPV, comparer),
                viridianCall("Epstein-Barr virus", "Human gammaherpesvirus 4", VirusType.EBV, comparer),
                viridianCall("Human herpesvirus 8", "Human gammaherpesvirus 8", VirusType.HHV8, comparer));

        List<Mismatch> mismatches = Lists.newArrayList();
        comparer.compareItems(mismatches, MatchLevel.REPORTABLE, true, true, expectedItems, newItems);
        CommonUtils.compareAbsentEntries(comparer, SAMPLE_ID, mismatches);

        Map<String, MismatchType> typesByKey = mismatches.stream()
                .collect(Collectors.toMap(x -> x.nonNullItem().key(), x -> x.Type));

        assertEquals(Map.of(
                "Human papillomavirus", MismatchType.FULL_MATCH,
                "Merkel cell polyomavirus", MismatchType.OLD_ONLY,
                "Human gammaherpesvirus 4", MismatchType.ABSENT_FOUND,
                "Human gammaherpesvirus 8", MismatchType.NEW_ONLY,
                "Hepatitis B virus", MismatchType.ABSENT_CONFIRMED), typesByKey);
    }

    private static ComparableItem viridianCall(
            final String virusName, final String virusGroup, final VirusType virusType, final VirusComparer comparer)
    {
        return VirusData.fromViridian(new VirusReport(
                virusName, virusGroup, ReportQcStatus.NO_ABNORMALITIES, virusType, 2, 0.9, 20, 2.0, ClonalityStatus.CLONAL, true),
                comparer.fieldsList());
    }

    @Test(expected = IllegalArgumentException.class)
    public void testFromConfigVirusAndViridianDirs() throws IOException
    {
        samplePaths(temp.newFolder(), Map.of(VIRUS_DIR_CFG, "virusinterpreter", VIRIDIAN_DIR_CFG, "viridian"));
    }

    private static PipelineSourcePaths samplePaths(final File sampleDir, final Map<String, String> config)
    {
        String sourceSuffix = "_" + SourceType.NEW.configStr();
        ConfigBuilder configBuilder = new ConfigBuilder();
        PipelineSourcePaths.registerConfig(configBuilder);
        configBuilder.setValue("sample_dir" + sourceSuffix, sampleDir.getAbsolutePath());
        config.forEach((key, value) -> configBuilder.setValue(key + sourceSuffix, value));

        PipelineSourcePaths configPaths = PipelineSourcePaths.fromConfig(SourceType.NEW, configBuilder);
        return PipelineSourcePaths.sampleInstance(configPaths, SAMPLE_ID, null);
    }

    private static void writeViridian(final File dir) throws IOException
    {
        dir.mkdir();
        VirusReport report = new VirusReport(
                "Human papillomavirus type 16", "Human papillomavirus", ReportQcStatus.NO_ABNORMALITIES, VirusType.HPV,
                4, 0.9, 20, 2.0, ClonalityStatus.CLONAL, true);
        VirusReportFile.write(VirusReportFile.generateFilename(dir.getPath(), SAMPLE_ID), List.of(report));
    }

    private static void writeVirusInterpreter(final File dir) throws IOException
    {
        dir.mkdir();
        AnnotatedVirusFile.write(
                AnnotatedVirusFile.generateFileName(dir.getPath(), SAMPLE_ID), List.of(
                        ImmutableAnnotatedVirus.builder()
                                .taxid(1)
                                .name("Human papillomavirus 16")
                                .qcStatus(VirusBreakendQCStatus.NO_ABNORMALITIES)
                                .integrations(4)
                                .interpretation(VirusType.HPV)
                                .percentageCovered(90)
                                .meanCoverage(20)
                                .expectedClonalCoverage(5.0)
                                .reported(true)
                                .blacklisted(false)
                                .virusDriverLikelihoodType(VirusLikelihoodType.HIGH)
                                .build()));
    }
}
