package com.hartwig.hmftools.compar.driver;

import static com.hartwig.hmftools.common.utils.file.FileDelimiters.TSV_DELIM;
import static com.hartwig.hmftools.compar.common.CategoryType.DRIVER;
import static com.hartwig.hmftools.compar.common.ExpectedCache.FLD_STATUS;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.driver.DriverType;
import com.hartwig.hmftools.compar.ComparConfig;
import com.hartwig.hmftools.compar.ComparableItem;
import com.hartwig.hmftools.compar.common.CommonUtils;
import com.hartwig.hmftools.compar.common.ExpectedCache;
import com.hartwig.hmftools.compar.common.ExpectedValue;
import com.hartwig.hmftools.compar.common.MatchLevel;
import com.hartwig.hmftools.compar.common.Mismatch;
import com.hartwig.hmftools.compar.common.MismatchType;
import com.hartwig.hmftools.compar.common.SourceData;
import com.hartwig.hmftools.compar.common.SourceType;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

public class DriverComparerTest
{
    @Rule
    public TemporaryFolder TempDir = new TemporaryFolder();

    private static final String SAMPLE_ID = "TEST";

    @Test
    public void expectedHomozygousDisruptionsAndAbsentOnes() throws IOException
    {
        File expectedFile = TempDir.newFile();
        Files.write(
                expectedFile.toPath(), List.of(
                        String.join(TSV_DELIM, "SampleId", "Category", "Key", "Status", "Remark"),
                        String.join(TSV_DELIM, SAMPLE_ID, "DRIVER", "HOM_DISRUPTION_TP53", "Present", "p53 IHC null"),
                        String.join(TSV_DELIM, SAMPLE_ID, "DRIVER", "HOM_DISRUPTION_PTEN", "Present", ""),
                        String.join(TSV_DELIM, SAMPLE_ID, "DRIVER", "HOM_DISRUPTION_RB1", "Absent", "IHC wildtype"),
                        String.join(TSV_DELIM, SAMPLE_ID, "DRIVER", "HOM_DISRUPTION_CDKN2A", "Absent", "")));

        ExpectedCache expectedCache = new ExpectedCache();
        expectedCache.loadFiles(expectedFile.getAbsolutePath());

        ComparConfig config = new ComparConfig();
        config.Sources.set(0, SourceData.fromExpectedSource(SourceType.OLD, expectedCache, null));
        DriverComparer comparer = new DriverComparer(config, Collections.emptyMap());

        Map<String, List<ExpectedValue>> expectedValuesByKey = expectedCache.sampleExpectedEntries(SAMPLE_ID, DRIVER).stream()
                .collect(Collectors.groupingBy(x -> x.Key));
        List<ComparableItem> expectedItems = comparer.loadFromExpected(expectedValuesByKey);

        List<ComparableItem> newItems = Lists.newArrayList(
                pipelineDriver("TP53", DriverType.HOM_DEL_DISRUPTION),
                pipelineDriver("RB1", DriverType.HOM_DUP_DISRUPTION),
                pipelineDriver("KRAS", DriverType.MUTATION));

        List<Mismatch> mismatches = Lists.newArrayList();
        comparer.compareItems(mismatches, MatchLevel.REPORTABLE, true, true, expectedItems, newItems);
        CommonUtils.compareAbsentEntries(comparer, SAMPLE_ID, mismatches);
        CommonUtils.dropUnlistedItems(comparer, SAMPLE_ID, mismatches);

        Map<String, MismatchType> typesByKey = mismatches.stream()
                .collect(Collectors.toMap(x -> x.nonNullItem().key(), x -> x.Type));

        assertEquals(
                Map.of(
                        "HOM_DISRUPTION_TP53", MismatchType.FULL_MATCH,
                        "HOM_DISRUPTION_PTEN", MismatchType.OLD_ONLY,
                        "HOM_DISRUPTION_RB1", MismatchType.ABSENT_FOUND,
                        "HOM_DISRUPTION_CDKN2A", MismatchType.ABSENT_CONFIRMED), typesByKey);
    }

    @Test
    public void expectedDriverKeysNameTheDriverTypeAndGene()
    {
        ExpectedDriverData homDisruption = ExpectedDriverData.fromKey("HOM_DISRUPTION_TP53");
        assertTrue(homDisruption.matches(pipelineDriver("TP53", DriverType.HOM_DEL_DISRUPTION)));
        assertTrue(homDisruption.matches(pipelineDriver("TP53", DriverType.HOM_DUP_DISRUPTION)));
        assertFalse(homDisruption.matches(pipelineDriver("TP53", DriverType.DISRUPTION)));
        assertFalse(homDisruption.matches(pipelineDriver("PTEN", DriverType.HOM_DEL_DISRUPTION)));

        ExpectedDriverData homDelDisruption = ExpectedDriverData.fromKey("HOM_DEL_DISRUPTION_TP53");
        assertTrue(homDelDisruption.matches(pipelineDriver("TP53", DriverType.HOM_DEL_DISRUPTION)));
        assertFalse(homDelDisruption.matches(pipelineDriver("TP53", DriverType.HOM_DUP_DISRUPTION)));
        assertTrue(pipelineDriver("TP53", DriverType.HOM_DEL_DISRUPTION).matches(homDelDisruption));

        assertEquals("CDKN2A", ExpectedDriverData.fromKey("DEL_CDKN2A").geneName());
        assertThrows(IllegalArgumentException.class, () -> ExpectedDriverData.fromKey("TP53"));
        assertThrows(IllegalArgumentException.class, () -> ExpectedDriverData.fromKey("HOM_DISRUPTION_"));
    }

    @Test
    public void expectedDriverRowsWithFieldValuesAreRejected()
    {
        DriverComparer comparer = new DriverComparer(new ComparConfig(), Collections.emptyMap());

        assertThrows(
                IllegalArgumentException.class,
                () -> comparer.loadFromExpected(Map.of("AMP_ERBB2", List.of(new ExpectedValue("AMP_ERBB2", "Likelihood", "1", false)))));

        List<ComparableItem> items = comparer.loadFromExpected(
                Map.of("AMP_ERBB2", List.of(new ExpectedValue("AMP_ERBB2", FLD_STATUS, "", false))));

        assertEquals(1, items.size());
    }

    private static DriverData pipelineDriver(final String gene, final DriverType driverType)
    {
        return TestDriverDataBuilder.BUILDER.create(b ->
        {
            b.gene = gene;
            b.driver = driverType;
            b.isCanonical = true;
            b.checkTranscript = false;
        });
    }
}
