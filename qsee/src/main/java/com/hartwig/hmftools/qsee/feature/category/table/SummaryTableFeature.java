package com.hartwig.hmftools.qsee.feature.category.table;

import static com.hartwig.hmftools.qsee.feature.NumberFormat.LOG10;
import static com.hartwig.hmftools.qsee.feature.NumberFormat.NUMBER;
import static com.hartwig.hmftools.qsee.feature.NumberFormat.PERCENT;

import java.util.Arrays;
import java.util.EnumMap;
import java.util.List;

import com.hartwig.hmftools.qsee.feature.Feature;
import com.hartwig.hmftools.qsee.feature.FeatureKey;
import com.hartwig.hmftools.qsee.feature.FeatureMetadata;
import com.hartwig.hmftools.qsee.feature.FeatureType;
import com.hartwig.hmftools.qsee.feature.NumberFormat;
import com.hartwig.hmftools.qsee.feature.SourceTool;
import com.hartwig.hmftools.qsee.status.QcStatus;
import com.hartwig.hmftools.qsee.threshold.QcThreshold;

public enum SummaryTableFeature
{
    MEAN_COVERAGE(SourceTool.BAM_METRICS, SummaryTableGroup.MAPPING, "Mean coverage", NUMBER),
    MAPPED_PROPORTION(SourceTool.BAM_METRICS, SummaryTableGroup.MAPPING, "Mapped proportion", PERCENT),
    COVERAGE_ABOVE_10(SourceTool.BAM_METRICS, SummaryTableGroup.MAPPING, "Coverage >10x", PERCENT),
    COVERAGE_ABOVE_20(SourceTool.BAM_METRICS, SummaryTableGroup.MAPPING, "Coverage >20x", PERCENT),
    COVERAGE_ABOVE_30(SourceTool.BAM_METRICS, SummaryTableGroup.MAPPING, "Coverage >30x", PERCENT),
    COVERAGE_ABOVE_60(SourceTool.BAM_METRICS, SummaryTableGroup.MAPPING, "Coverage >60x", PERCENT),
    COVERAGE_ABOVE_100(SourceTool.BAM_METRICS, SummaryTableGroup.MAPPING, "Coverage >100x", PERCENT),
    COVERAGE_ABOVE_250(SourceTool.BAM_METRICS, SummaryTableGroup.MAPPING, "Coverage >250x", PERCENT),
    LOW_BASE_QUAL(SourceTool.BAM_METRICS, SummaryTableGroup.MAPPING, "Low qual. bases", PERCENT),
    LOW_MAP_QUAL(SourceTool.BAM_METRICS, SummaryTableGroup.MAPPING, "Low map qual. reads", PERCENT),
    DUPLICATE_READS(SourceTool.BAM_METRICS, SummaryTableGroup.MAPPING, "Duplicate reads", PERCENT),
    DUAL_STRAND_READS(SourceTool.BAM_METRICS, SummaryTableGroup.MAPPING, "Dual-strand reads", PERCENT),
    LOW_COVERAGE_EXONS(SourceTool.BAM_METRICS, SummaryTableGroup.MAPPING, "Low coverage exons", PERCENT),

    PURITY(SourceTool.PURPLE, SummaryTableGroup.COPY_NUMBER, "Purity", PERCENT),
    PLOIDY(SourceTool.PURPLE, SummaryTableGroup.COPY_NUMBER, "Ploidy", NUMBER),
    LOH_PERCENT(SourceTool.PURPLE, SummaryTableGroup.COPY_NUMBER, "LOH", PERCENT),
    DELETED_GENES(SourceTool.PURPLE, SummaryTableGroup.COPY_NUMBER, "Deleted genes", LOG10),
    UNSUPPORTED_CN_SEGMENTS(SourceTool.PURPLE, SummaryTableGroup.COPY_NUMBER, "Unsupported CN segs", LOG10),

    TINC(SourceTool.PURPLE, SummaryTableGroup.CONTAMINATION, "Tumor in normal", PERCENT),
    CONTAMINATION(SourceTool.PURPLE, SummaryTableGroup.CONTAMINATION, "Other DNA", PERCENT),

    TMB_SMALL_VARIANTS(SourceTool.PURPLE, SummaryTableGroup.TMB, "SNVs/indels per MB", LOG10),
    TMB_MS_INDELS(SourceTool.PURPLE, SummaryTableGroup.TMB, "MS indels per MB", LOG10),
    TMB_STRUCTURAL_VARIANTS(SourceTool.PURPLE, SummaryTableGroup.TMB, "SVs per MB", LOG10);

    private final SourceTool mSourceTool;
    private final SummaryTableGroup mGroup;
    private final String mDisplayName;
    private final NumberFormat mNumberFormat;

    SummaryTableFeature(SourceTool sourceTool, SummaryTableGroup group, String displayName, NumberFormat numberFormat)
    {
        mSourceTool = sourceTool;
        mGroup = group;
        mDisplayName = displayName;
        mNumberFormat = numberFormat;
    }

    public static List<SourceTool> sourceTools()
    {
        return Arrays.stream(values()).map(SummaryTableFeature::sourceTool).distinct().sorted().toList();
    }

    public SourceTool sourceTool() { return mSourceTool; }
    public SummaryTableGroup group() { return mGroup; }
    public String displayName() { return mDisplayName; }
    public NumberFormat numberFormat() { return mNumberFormat; }

    public static void putFeature(EnumMap<SummaryTableFeature, Feature> featuresMap, SummaryTableFeature summaryTableFeature,
            double value, QcStatus qcStatus)
    {
        FeatureKey key = new FeatureKey(summaryTableFeature.toString(), FeatureType.SUMMARY_TABLE, summaryTableFeature.sourceTool());

        FeatureMetadata metadata = FeatureMetadata.builder()
                .featureGroup(summaryTableFeature.group().displayName())
                .displayName(summaryTableFeature.displayName())
                .numberFormat(summaryTableFeature.numberFormat())
                .qcStatus(qcStatus)
                .build();

        Feature feature = new Feature(key, value, metadata);
        featuresMap.put(summaryTableFeature, feature);
    }

    public static void putFeature(EnumMap<SummaryTableFeature, Feature> featuresMap, SummaryTableFeature summaryTableFeature,
            double value, QcThreshold qcThreshold)
    {
        putFeature(featuresMap, summaryTableFeature, value, qcThreshold.getSampleQcStatus(value));
    }
}
