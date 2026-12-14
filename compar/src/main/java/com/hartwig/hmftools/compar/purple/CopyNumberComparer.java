package com.hartwig.hmftools.compar.purple;

import static com.hartwig.hmftools.compar.common.CategoryType.COPY_NUMBER;
import static com.hartwig.hmftools.compar.ComparConfig.CMP_LOGGER;
import static com.hartwig.hmftools.compar.FieldCheckCache.getOrMakeFieldCheck;
import static com.hartwig.hmftools.compar.common.ComparConstants.COPY_NUMBER_ABS_THRESHOLD;
import static com.hartwig.hmftools.compar.common.ComparConstants.COPY_NUMBER_PERC_THRESHOLD;
import static com.hartwig.hmftools.compar.common.SourceType.OLD;

import java.io.IOException;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.purple.PurpleCopyNumber;
import com.hartwig.hmftools.common.purple.PurpleCopyNumberFile;
import com.hartwig.hmftools.compar.common.CategoryType;
import com.hartwig.hmftools.compar.common.ExpectedValue;
import com.hartwig.hmftools.compar.common.MatchLevel;
import com.hartwig.hmftools.compar.common.Mismatch;
import com.hartwig.hmftools.compar.ComparConfig;
import com.hartwig.hmftools.compar.ComparableItem;
import com.hartwig.hmftools.compar.common.PipelineSourcePaths;
import com.hartwig.hmftools.compar.ItemComparer;
import com.hartwig.hmftools.compar.common.field.FieldCheck;
import com.hartwig.hmftools.compar.common.field.FieldInfo;

public class CopyNumberComparer extends ItemComparer
{
    protected enum Fields
    {
        CopyNumber,
        MajorAlleleCopyNumber,
        Method;
    }

    public CopyNumberComparer(final ComparConfig config, final Map<String, FieldCheck> fieldCheckMap)
    {
        super(config);

        mFields.add(new FieldInfo(
                Fields.CopyNumber.toString(),
                getOrMakeFieldCheck(fieldCheckMap, Fields.CopyNumber.toString(), COPY_NUMBER_ABS_THRESHOLD, COPY_NUMBER_PERC_THRESHOLD),
                "%.2f"));

        mFields.add(new FieldInfo(
                Fields.MajorAlleleCopyNumber.toString(),
                getOrMakeFieldCheck(
                        fieldCheckMap, Fields.MajorAlleleCopyNumber.toString(), COPY_NUMBER_ABS_THRESHOLD, COPY_NUMBER_PERC_THRESHOLD),
                "%.2f"));

        mFields.add(new FieldInfo(
                Fields.Method.toString(), getOrMakeFieldCheck(fieldCheckMap, Fields.Method.toString()), null));
    }

    @Override
    public CategoryType category() { return COPY_NUMBER; }

    // segments are never reported, but expected copy numbers name the positions to compare, at either match level
    @Override
    public boolean hasReportable()
    {
        return mConfig != null && mConfig.getSourceData(OLD) != null && mConfig.isExpectedSourced(OLD);
    }

    @Override
    public List<String> displayFieldNames()
    {
        return Arrays.stream(Fields.values()).map(x -> x.toString()).collect(Collectors.toList());
    }

    @Override
    public List<ComparableItem> loadFromFile(final String sampleId, final String germlineSampleId, final PipelineSourcePaths fileSources)
    {
        final List<ComparableItem> comparableItems = Lists.newArrayList();

        try
        {
            List<PurpleCopyNumber> copyNumbers = PurpleCopyNumberFile.read(PurpleCopyNumberFile.generateFilenameForReading(
                    fileSources.Purple, sampleId));

            copyNumbers.forEach(x -> comparableItems.add(createCopyNumberData(x)));
        }
        catch(IOException e)
        {
            CMP_LOGGER.warn("sample({}) failed to read copy number data: {}", sampleId, e.toString());
            return null;
        }

        return comparableItems;
    }

    @Override
    public List<ComparableItem> loadFromExpected(final Map<String, List<ExpectedValue>> valuesByKey)
    {
        List<ComparableItem> items = Lists.newArrayList();

        for(List<ExpectedValue> expectedValues : valuesByKey.values())
        {
            ExpectedCopyNumberData copyNumber = ExpectedCopyNumberData.fromExpected(expectedValues, mFields);
            copyNumber.setRemark(ExpectedValue.remark(expectedValues));
            items.add(copyNumber);
        }

        return items;
    }

    @Override
    public void compareItems(
            final List<Mismatch> mismatches, final MatchLevel matchLevel, final boolean includeMatches,
            final boolean includesExpected, final List<ComparableItem> oldItems, final List<ComparableItem> newItems)
    {
        if(!includesExpected)
        {
            super.compareItems(mismatches, matchLevel, includeMatches, includesExpected, oldItems, newItems);
            return;
        }

        // each expected position is compared with the segment covering it, once per position, and no other segment is compared;
        // segments are never reported, so they are compared as at DETAILED, where a passing segment counts as called
        List<ComparableItem> coveringItems = Lists.newArrayList();

        for(ComparableItem expectedItem : oldItems)
        {
            newItems.stream().filter(expectedItem::matches).findFirst().ifPresent(coveringItems::add);
        }

        super.compareItems(mismatches, MatchLevel.DETAILED, includeMatches, includesExpected, oldItems, coveringItems);
    }

    private CopyNumberData createCopyNumberData(final PurpleCopyNumber copyNumber)
    {
        return new CopyNumberData(
                copyNumber.chromosome(), copyNumber.start(), copyNumber.end(),
                copyNumber.averageTumorCopyNumber(), copyNumber.majorAlleleCopyNumber(),
                copyNumber.method(), mFields);
    }
}
