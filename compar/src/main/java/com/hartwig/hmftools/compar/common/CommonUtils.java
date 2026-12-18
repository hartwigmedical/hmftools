package com.hartwig.hmftools.compar.common;

import static com.hartwig.hmftools.common.genome.refgenome.GenomeLiftoverCache.UNMAPPED_POSITION;
import static com.hartwig.hmftools.common.genome.refgenome.RefGenomeVersion.V37;
import static com.hartwig.hmftools.common.genome.refgenome.RefGenomeVersion.V38;
import static com.hartwig.hmftools.compar.ComparConfig.CMP_LOGGER;
import static com.hartwig.hmftools.compar.common.ExpectedCache.FLD_STATUS;
import static com.hartwig.hmftools.compar.common.MatchLevel.REPORTABLE;
import static com.hartwig.hmftools.compar.common.MismatchType.ABSENT_CONFIRMED;
import static com.hartwig.hmftools.compar.common.MismatchType.ABSENT_FOUND;
import static com.hartwig.hmftools.compar.common.MismatchType.FULL_MATCH;
import static com.hartwig.hmftools.compar.common.MismatchType.INVALID_BOTH;
import static com.hartwig.hmftools.compar.common.MismatchType.INVALID_NEW;
import static com.hartwig.hmftools.compar.common.MismatchType.INVALID_OLD;
import static com.hartwig.hmftools.compar.common.MismatchType.NEW_ONLY;
import static com.hartwig.hmftools.compar.common.MismatchType.OLD_ONLY;
import static com.hartwig.hmftools.compar.common.MismatchType.VALUE;

import java.io.File;
import java.nio.file.Files;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.stream.Collectors;

import com.google.common.collect.Lists;
import com.google.common.collect.Maps;
import com.hartwig.hmftools.common.genome.chromosome.HumanChromosome;
import com.hartwig.hmftools.common.genome.refgenome.GenomeLiftoverCache;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeVersion;
import com.hartwig.hmftools.common.region.BasePosition;
import com.hartwig.hmftools.compar.ComparConfig;
import com.hartwig.hmftools.compar.ComparableItem;
import com.hartwig.hmftools.compar.ItemComparer;
import com.hartwig.hmftools.compar.common.field.FieldInfo;
import com.hartwig.hmftools.compar.common.field.FieldValue;

import org.jetbrains.annotations.Nullable;

public class CommonUtils
{
    public static boolean processSample(
            final ItemComparer comparer, final ComparConfig config, final String sampleId, final List<Mismatch> mismatches)
    {
        MatchLevel matchLevel = config.MatchingLevel;

        Map<SourceType,List<ComparableItem>> sourceItems = Maps.newHashMap();
        boolean includesExpected = false;

        for(SourceData source : config.Sources)
        {
            String sourceSampleId = config.sourceSampleId(source.Type, sampleId);
            String sourceReferenceId = config.sourceReferenceId(source.Type, sampleId);
            List<ComparableItem> items = null;

            if(source.PipelinePaths != null)
            {
                PipelineSourcePaths fileSources = PipelineSourcePaths.sampleInstance(source.PipelinePaths, sourceSampleId, sourceReferenceId);
                items = comparer.loadFromFile(sourceSampleId, sourceReferenceId, fileSources);
            }
            else
            {
                includesExpected = true;
                sourceItems.put(source.Type, Collections.emptyList()); // by default nothing found, but not the same as invalid

                List<ExpectedValue> expectedValues = source.Expected.sampleExpectedEntries(sampleId, comparer.category());

                if(expectedValues == null || expectedValues.isEmpty())
                {
                    if(!comparer.isMultiItem())
                        return true;

                    continue;
                }

                if(!hasValidExpectedFields(comparer, expectedValues))
                    return false;

                // group by items keys
                Map<String, List<ExpectedValue>> expectedValuesByKey = expectedValues.stream().collect(Collectors.groupingBy(x -> x.Key));

                items = comparer.loadFromExpected(expectedValuesByKey);
            }

            if(items != null)
            {
                sourceItems.put(source.Type, items);
            }
        }

        if(sourceItems.containsKey(SourceType.OLD) && sourceItems.containsKey(SourceType.NEW))
        {
            comparer.compareItems(
                    mismatches, matchLevel, config.IncludeMatches, includesExpected,
                    sourceItems.get(SourceType.OLD), sourceItems.get(SourceType.NEW));

            compareAbsentEntries(comparer, sampleId, mismatches);

            return true;
        }

        InvalidDataItem invalidDataItem = new InvalidDataItem(comparer.category());

        if(!sourceItems.containsKey(SourceType.OLD) && !sourceItems.containsKey(SourceType.NEW))
        {
            mismatches.add(new Mismatch(invalidDataItem, null, INVALID_BOTH, Collections.EMPTY_LIST));
        }
        else if(!sourceItems.containsKey(SourceType.OLD))
        {
            mismatches.add(new Mismatch(invalidDataItem, null, INVALID_OLD, Collections.EMPTY_LIST));
        }
        else if(!sourceItems.containsKey(SourceType.NEW))
        {
            mismatches.add(new Mismatch(invalidDataItem, null, INVALID_NEW, Collections.EMPTY_LIST));
        }

        return false;
    }

    public static boolean hasValidExpectedFields(final ItemComparer comparer, final List<ExpectedValue> expectedValues)
    {
        List<FieldInfo> fields = comparer.fieldsList();

        for(ExpectedValue expectedValue : expectedValues)
        {
            if(expectedValue.FieldName.equals(FLD_STATUS))
                continue;

            if(fields.stream().noneMatch(x -> x.Name.equals(expectedValue.FieldName)))
            {
                CMP_LOGGER.error("category({}) invalid expected entry({})", comparer.category(), expectedValue);
                return false;
            }
        }

        return true;
    }

    public static void compareAbsentEntries(final ItemComparer comparer, final String sampleId, final List<Mismatch> mismatches)
    {
        ExpectedCache expected = comparer.config().getSourceData(SourceType.OLD).Expected;

        if(expected == null)
            return;

        Map<String, List<ExpectedValue>> absentValuesByKey = expected.sampleAbsentEntries(sampleId, comparer.category()).stream()
                .collect(Collectors.groupingBy(x -> x.Key, TreeMap::new, Collectors.toList()));

        List<ComparableItem> absentItems = comparer.loadFromExpected(absentValuesByKey);

        for(ComparableItem absentItem : absentItems)
        {
            if(mismatches.stream().noneMatch(x -> x.Type == NEW_ONLY && absentItem.matches(x.NewItem)))
                mismatches.add(new Mismatch(absentItem, null, ABSENT_CONFIRMED, Collections.emptyList()));
        }

        for(int i = 0; i < mismatches.size(); ++i)
        {
            Mismatch mismatch = mismatches.get(i);

            if(mismatch.Type != NEW_ONLY)
                continue;

            for(ComparableItem absentItem : absentItems)
            {
                if(absentItem.matches(mismatch.NewItem))
                {
                    mismatches.set(i, new Mismatch(absentItem, mismatch.NewItem, ABSENT_FOUND, Collections.emptyList()));
                    break;
                }
            }
        }
    }

    public static void dropUnlistedItems(final ItemComparer comparer, final String sampleId, final List<Mismatch> mismatches)
    {
        ExpectedCache expected = comparer.config().getSourceData(SourceType.OLD).Expected;

        if(expected == null)
            return;

        List<ExpectedValue> listedValues = Lists.newArrayList(expected.sampleExpectedEntries(sampleId, comparer.category()));
        listedValues.addAll(expected.sampleAbsentEntries(sampleId, comparer.category()));

        List<ComparableItem> listedItems = comparer.loadFromExpected(listedValues.stream().collect(Collectors.groupingBy(x -> x.Key)));

        mismatches.removeIf(x -> x.Type == NEW_ONLY && listedItems.stream().noneMatch(y -> y.matches(x.NewItem)));
    }

    public static void compareItems(
            final ItemComparer comparer, final List<Mismatch> mismatches, final MatchLevel matchLevel, final boolean includeMatches,
            final boolean includesExpected, final List<ComparableItem> oldItems, final List<ComparableItem> newItems)
    {
        boolean oldExpectedSourced = comparer.config().isExpectedSourced(SourceType.OLD);

        int index1 = 0;
        while(index1 < oldItems.size())
        {
            final ComparableItem item1 = oldItems.get(index1);

            boolean matched = false;

            int index2 = 0;
            while(index2 < newItems.size())
            {
                final ComparableItem item2 = newItems.get(index2);

                if(item1.matches(item2))
                {
                    oldItems.remove(index1);
                    newItems.remove(index2);
                    matched = true;

                    // skip checking for diffs if the items are not reportable
                    boolean checkMismatch = matchLevel != REPORTABLE || item1.reportable() || item2.reportable()
                            || oldExpectedSourced;

                    if(checkMismatch)
                    {
                        Mismatch mismatch = item1.findMismatch(comparer, item2, matchLevel, includeMatches, includesExpected);

                        if(mismatch != null)
                        {
                            mismatches.add(mismatch);
                        }
                    }

                    break;
                }
                else
                {
                    ++index2;
                }
            }

            if(!matched)
            {
                ++index1;
            }
        }

        if(oldItems.isEmpty() && newItems.isEmpty())
        {
            return;
        }

        List<String> emptyDiffs = Lists.newArrayList();

        oldItems.stream().filter(x -> matchLevel != REPORTABLE || x.reportable() || oldExpectedSourced)
                .forEach(x -> mismatches.add(new Mismatch(x, null, OLD_ONLY, emptyDiffs)));

        newItems.stream().filter(x -> matchLevel != REPORTABLE || x.reportable())
                .forEach(x -> mismatches.add(new Mismatch(null, x, NEW_ONLY, emptyDiffs)));
    }

    public static List<String> findDiffs(final ItemComparer comparer, final ComparableItem oldItem, final ComparableItem newItem)
    {
        return findDiffs(comparer.fieldsList(), oldItem.fieldValues(), newItem.fieldValues());
    }

    public static List<String> findDiffs(
            final List<FieldInfo> fields, final Map<String,FieldValue> oldFieldValues, final Map<String,FieldValue> newFieldValues)
    {
        List<String> diffs = Lists.newArrayList();

        // find and compare fields present in both items
        for(FieldInfo field : fields)
        {
            if(!field.FieldCheck.IsCompared)
                continue;

            FieldValue oldValue = oldFieldValues.get(field.Name);
            FieldValue newValue = newFieldValues.get(field.Name);

            if(oldValue == null || newValue == null)
                continue;

            if(oldValue.hasDifference(newValue))
            {
                oldValue.addDiffInfo(oldValue, newValue, diffs);
            }
        }

        return diffs;
    }

    public static BasePosition determineComparisonGenomePosition(
            final String chromosome, final int position, final SourceType sourceType,
            final boolean requiresLiftover, final GenomeLiftoverCache liftoverCache)
    {
        if(requiresLiftover && liftoverCache.hasMappings())
        {
            RefGenomeVersion destVersion = sourceType == SourceType.OLD ? V38 : V37;
            int newPosition = liftoverCache.convertPosition(chromosome, position, destVersion);

            if(newPosition != UNMAPPED_POSITION)
            {
                return new BasePosition(destVersion.versionedChromosome(chromosome), newPosition);
            }
        }

        return new BasePosition(chromosome, position);
    }

    public static String determineComparisonChromosome(final String chromosome, final boolean requiresLiftover)
    {
        if(requiresLiftover)
        {
            return HumanChromosome.fromString(chromosome).name().substring(1);
        }
        else
        {
            return chromosome;
        }
    }

    public static boolean fileExists(final String filename)
    {
        return Files.exists(new File(filename).toPath());
    }

    public static String formOutputFilePrefix(final String outputDir, final String fileName, @Nullable final String outputId)
    {
        String filePrefix = outputDir + fileName;

        if(outputId != null)
            filePrefix += "." + outputId;

        return filePrefix;
    }

    public static Mismatch createMismatchFromDiffs(
            final ComparableItem oldItem, final ComparableItem newItem, final List<String> diffs,
            final MatchLevel matchLevel, final boolean includeMatches, final boolean includesExpected)
    {
        boolean oldCountsAsCalled = countsAsCalled(oldItem, matchLevel, includesExpected);
        boolean newCountsAsCalled = countsAsCalled(newItem, matchLevel, false);

        // ignore unimportant differences
        if(!oldCountsAsCalled && !newCountsAsCalled)
            return null;

        if(!newCountsAsCalled)
            return new Mismatch(oldItem, newItem, OLD_ONLY, diffs);

        if(!oldCountsAsCalled)
            return new Mismatch(oldItem, newItem, NEW_ONLY, diffs);

        if(!diffs.isEmpty())
            return new Mismatch(oldItem, newItem, VALUE, diffs);

        // ignore perfect matches when not including matches
        return includeMatches ? new Mismatch(oldItem, newItem, FULL_MATCH, diffs) : null;
    }

    public static boolean countsAsCalled(final ComparableItem item, final MatchLevel matchLevel, final boolean includesExpected)
    {
        return matchLevel == REPORTABLE && !includesExpected ? item.reportable() : item.isPass();
    }
}
