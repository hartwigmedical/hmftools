package com.hartwig.hmftools.compar.peach;

import static com.hartwig.hmftools.common.utils.file.FileDelimiters.TSV_DELIM;
import static com.hartwig.hmftools.compar.common.CategoryType.PEACH;

import static org.junit.Assert.assertEquals;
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
import com.hartwig.hmftools.compar.ComparConfig;
import com.hartwig.hmftools.compar.ComparableItem;
import com.hartwig.hmftools.compar.common.ExpectedCache;
import com.hartwig.hmftools.compar.common.ExpectedValue;
import com.hartwig.hmftools.compar.common.MatchLevel;
import com.hartwig.hmftools.compar.common.Mismatch;
import com.hartwig.hmftools.compar.common.MismatchType;
import com.hartwig.hmftools.compar.common.SourceData;
import com.hartwig.hmftools.compar.common.SourceType;
import com.hartwig.hmftools.compar.common.field.FieldInfo;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

public class PeachComparerTest
{
    @Rule
    public TemporaryFolder TempDir = new TemporaryFolder();

    @Test
    public void expectedHaplotypesAreComparedOnGivenFields() throws IOException
    {
        File expectedFile = TempDir.newFile();
        Files.write(
                expectedFile.toPath(), List.of(
                        String.join(TSV_DELIM, "SampleId", "Category", "Key", "AlleleCount", "Remark"),
                        String.join(TSV_DELIM, "TEST", "PEACH", "DPYD *1", "2", ""),
                        String.join(TSV_DELIM, "TEST", "PEACH", "UGT1A1 *1", "1", ""),
                        String.join(TSV_DELIM, "TEST", "PEACH", "UGT1A1 *28", "1", "*1/*28 by genotyping array")));

        ExpectedCache expectedCache = new ExpectedCache();
        expectedCache.loadFiles(expectedFile.getAbsolutePath());

        Map<String, List<ExpectedValue>> expectedValuesByKey = expectedCache.sampleExpectedEntries("TEST", PEACH).stream()
                .collect(Collectors.groupingBy(x -> x.Key));

        ComparConfig config = new ComparConfig();
        config.Sources.set(0, SourceData.fromExpectedSource(SourceType.OLD, expectedCache, null));
        PeachComparer comparer = new PeachComparer(config, Collections.emptyMap());
        List<ComparableItem> expectedItems = comparer.loadFromExpected(expectedValuesByKey);

        List<ComparableItem> newItems = Lists.newArrayList(
                TestPeachDataBuilder.BUILDER.create(b ->
                {
                    b.allele = "*1";
                    b.alleleCount = 1;
                    b.function = "Normal Function";
                }),
                TestPeachDataBuilder.BUILDER.create(b -> b.alleleCount = 1),
                TestPeachDataBuilder.BUILDER.createWithAlternateDefaults());

        List<Mismatch> mismatches = Lists.newArrayList();
        comparer.compareItems(mismatches, MatchLevel.REPORTABLE, true, true, expectedItems, newItems);

        Map<String, Mismatch> mismatchesByKey = mismatches.stream()
                .collect(Collectors.toMap(x -> x.nonNullItem().key(), x -> x));

        assertEquals(4, mismatchesByKey.size());
        assertEquals(MismatchType.VALUE, mismatchesByKey.get("DPYD *1").Type);
        assertEquals(1, mismatchesByKey.get("DPYD *1").DiffValues.size());
        assertTrue(mismatchesByKey.get("DPYD *1").DiffValues.get(0).startsWith("AlleleCount("));
        assertEquals(MismatchType.NEW_ONLY, mismatchesByKey.get("DPYD *2A").Type);
        assertEquals(MismatchType.OLD_ONLY, mismatchesByKey.get("UGT1A1 *1").Type);
        assertEquals(MismatchType.FULL_MATCH, mismatchesByKey.get("UGT1A1 *28").Type);
        assertEquals("*1/*28 by genotyping array", mismatchesByKey.get("UGT1A1 *28").OldItem.remark());
    }

    @Test
    public void genesTheExpectedFindingsDontListAreNotCompared()
    {
        ComparConfig config = new ComparConfig();
        config.Sources.set(0, SourceData.fromExpectedSource(SourceType.OLD, new ExpectedCache(), null));
        PeachComparer comparer = new PeachComparer(config, Collections.emptyMap());

        List<ComparableItem> expectedItems = comparer.loadFromExpected(Map.of(
                "DPYD *1", List.of(
                        new ExpectedValue("DPYD *1", "AlleleCount", "2", false))));

        List<ComparableItem> newItems = Lists.newArrayList(
                TestPeachDataBuilder.BUILDER.create(b ->
                {
                    b.allele = "*1";
                    b.function = "Normal Function";
                }),
                TestPeachDataBuilder.BUILDER.createWithAlternateDefaults());

        List<Mismatch> mismatches = Lists.newArrayList();
        comparer.compareItems(mismatches, MatchLevel.REPORTABLE, true, true, expectedItems, newItems);

        assertEquals(1, mismatches.size());
        assertEquals(MismatchType.FULL_MATCH, mismatches.get(0).Type);
        assertEquals("DPYD *1", mismatches.get(0).nonNullItem().key());

        mismatches.clear();
        comparer.compareItems(mismatches, MatchLevel.REPORTABLE, true, false, expectedItems, newItems);

        assertEquals(2, mismatches.size());
    }

    @Test
    public void invalidExpectedKeysAreRejected()
    {
        List<FieldInfo> fields = new PeachComparer(new ComparConfig(), Collections.emptyMap()).fieldsList();

        for(String key : List.of("DPYD", "DPYD  *2A", "DPYD *2A "))
        {
            assertThrows(
                    IllegalArgumentException.class,
                    () -> PeachData.fromExpected(List.of(new ExpectedValue(key, "AlleleCount", "2", false)), fields));
        }

        PeachData unresolved = PeachData.fromExpected(
                List.of(new ExpectedValue("DPYD Unresolved Haplotype", "AlleleCount", "2", false)), fields);

        assertEquals("DPYD Unresolved Haplotype", unresolved.key());
    }
}
