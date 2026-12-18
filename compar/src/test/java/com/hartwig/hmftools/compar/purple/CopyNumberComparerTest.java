package com.hartwig.hmftools.compar.purple;

import static com.hartwig.hmftools.common.utils.file.FileDelimiters.TSV_DELIM;
import static com.hartwig.hmftools.compar.common.CategoryType.COPY_NUMBER;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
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

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

public class CopyNumberComparerTest
{
    @Rule
    public TemporaryFolder TempDir = new TemporaryFolder();

    @Test
    public void expectedCopyNumbersAreComparedWithTheSegmentAtTheirPosition() throws IOException
    {
        File expectedFile = TempDir.newFile();
        Files.write(
                expectedFile.toPath(), List.of(
                        String.join(TSV_DELIM, "SampleId", "Category", "Key", "CopyNumber", "Remark"),
                        String.join(TSV_DELIM, "TEST", "COPY_NUMBER", "chr9:44000000", "3", "CEP9"),
                        String.join(TSV_DELIM, "TEST", "COPY_NUMBER", "chr9:5050000", "3", "JAK2 9p24"),
                        String.join(TSV_DELIM, "TEST", "COPY_NUMBER", "chr13:20000000", "3", "CEP13"),
                        String.join(TSV_DELIM, "TEST", "COPY_NUMBER", "chr16:40000000", "3", "CEP16")));

        ExpectedCache expectedCache = new ExpectedCache();
        expectedCache.loadFiles(expectedFile.getAbsolutePath());

        ComparConfig config = new ComparConfig();
        config.Sources.set(0, SourceData.fromExpectedSource(SourceType.OLD, expectedCache, null));
        CopyNumberComparer comparer = new CopyNumberComparer(config, Collections.emptyMap());
        assertTrue(comparer.hasReportable());
        assertFalse(new CopyNumberComparer(new ComparConfig(), Collections.emptyMap()).hasReportable());

        Map<String, List<ExpectedValue>> expectedValuesByKey = expectedCache.sampleExpectedEntries("TEST", COPY_NUMBER).stream()
                .collect(Collectors.groupingBy(x -> x.Key));
        List<ComparableItem> expectedItems = comparer.loadFromExpected(expectedValuesByKey);

        List<ComparableItem> newItems = Lists.newArrayList(
                segment("chr1", 248000000, 2),
                segment("chr9", 138000000, 3.1),
                segment("chr13", 114000000, 2));

        List<Mismatch> mismatches = Lists.newArrayList();
        comparer.compareItems(mismatches, MatchLevel.REPORTABLE, true, true, expectedItems, newItems);

        Map<String, MismatchType> typesByKey = mismatches.stream()
                .collect(Collectors.toMap(x -> x.nonNullItem().key(), x -> x.Type));

        assertEquals(
                Map.of(
                        "chr9:44000000", MismatchType.FULL_MATCH,
                        "chr9:5050000", MismatchType.FULL_MATCH,
                        "chr13:20000000", MismatchType.VALUE,
                        "chr16:40000000", MismatchType.OLD_ONLY), typesByKey);
    }

    private static ComparableItem segment(final String chromosome, final int end, final double copyNumber)
    {
        return TestCopyNumberDataBuilder.BUILDER.create(b ->
        {
            b.chromosome = chromosome;
            b.positionStart = 1;
            b.positionEnd = end;
            b.copyNumber = copyNumber;
        });
    }
}
