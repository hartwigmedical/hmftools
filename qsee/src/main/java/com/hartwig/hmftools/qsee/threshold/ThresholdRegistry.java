package com.hartwig.hmftools.qsee.threshold;

import static com.hartwig.hmftools.qsee.common.QseeConstants.QC_LOGGER;
import static com.hartwig.hmftools.qsee.common.SampleType.NORMAL;
import static com.hartwig.hmftools.qsee.common.SampleType.TUMOR;
import static com.hartwig.hmftools.qsee.coverage.ExonCoverageQc.LOD_VAF;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.COVERAGE_ABOVE_10;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.COVERAGE_ABOVE_100;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.COVERAGE_ABOVE_20;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.COVERAGE_ABOVE_250;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.COVERAGE_ABOVE_30;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.COVERAGE_ABOVE_60;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.DUAL_STRAND_READS;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.DUPLICATE_READS;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.LOW_BASE_QUAL;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.LOW_COVERAGE_EXONS;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.LOW_MAP_QUAL;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.MAPPED_PROPORTION;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.MEAN_COVERAGE;
import static com.hartwig.hmftools.qsee.status.QcStatusType.FAIL;
import static com.hartwig.hmftools.qsee.status.QcStatusType.WARN;
import static com.hartwig.hmftools.qsee.threshold.ComparisonOperator.Direction.GREATER;
import static com.hartwig.hmftools.qsee.threshold.ComparisonOperator.Direction.LESS;

import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import com.google.common.annotations.VisibleForTesting;
import com.hartwig.hmftools.qsee.common.SampleType;
import com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature;
import com.hartwig.hmftools.qsee.status.QcStatusType;

public class ThresholdRegistry
{
    private static final List<ThresholdDefinition> REQUIRED_DEFINITIONS = List.of(
            new ThresholdDefinition(MEAN_COVERAGE.name(), TUMOR, WARN, LESS),
            new ThresholdDefinition(MEAN_COVERAGE.name(), NORMAL, WARN, LESS),
            new ThresholdDefinition(MAPPED_PROPORTION.name(), TUMOR, FAIL, LESS),
            new ThresholdDefinition(MAPPED_PROPORTION.name(), NORMAL, FAIL, LESS),
            new ThresholdDefinition(COVERAGE_ABOVE_10.name(), TUMOR, WARN, LESS),
            new ThresholdDefinition(COVERAGE_ABOVE_10.name(), NORMAL, WARN, LESS),
            new ThresholdDefinition(COVERAGE_ABOVE_20.name(), TUMOR, WARN, LESS),
            new ThresholdDefinition(COVERAGE_ABOVE_20.name(), NORMAL, WARN, LESS),
            new ThresholdDefinition(COVERAGE_ABOVE_30.name(), TUMOR, WARN, LESS),
            new ThresholdDefinition(COVERAGE_ABOVE_30.name(), NORMAL, WARN, LESS),
            new ThresholdDefinition(COVERAGE_ABOVE_60.name(), TUMOR, WARN, LESS),
            new ThresholdDefinition(COVERAGE_ABOVE_60.name(), NORMAL, WARN, LESS),
            new ThresholdDefinition(COVERAGE_ABOVE_100.name(), TUMOR, WARN, LESS),
            new ThresholdDefinition(COVERAGE_ABOVE_100.name(), NORMAL, WARN, LESS),
            new ThresholdDefinition(COVERAGE_ABOVE_250.name(), TUMOR, WARN, LESS),
            new ThresholdDefinition(COVERAGE_ABOVE_250.name(), NORMAL, WARN, LESS),
            new ThresholdDefinition(LOW_BASE_QUAL.name(), TUMOR, WARN, GREATER),
            new ThresholdDefinition(LOW_BASE_QUAL.name(), NORMAL, WARN, GREATER),
            new ThresholdDefinition(LOW_MAP_QUAL.name(), TUMOR, WARN, GREATER),
            new ThresholdDefinition(LOW_MAP_QUAL.name(), NORMAL, WARN, GREATER),
            new ThresholdDefinition(DUPLICATE_READS.name(), TUMOR, WARN, GREATER),
            new ThresholdDefinition(DUPLICATE_READS.name(), NORMAL, WARN, GREATER),
            new ThresholdDefinition(DUAL_STRAND_READS.name(), TUMOR, WARN, GREATER),
            new ThresholdDefinition(DUAL_STRAND_READS.name(), NORMAL, WARN, GREATER),
            new ThresholdDefinition(LOW_COVERAGE_EXONS.name(), TUMOR, WARN, GREATER),
            new ThresholdDefinition(LOW_COVERAGE_EXONS.name(), NORMAL, WARN, GREATER),

            new ThresholdDefinition(LOD_VAF, TUMOR, WARN, GREATER),
            new ThresholdDefinition(LOD_VAF, NORMAL, WARN, GREATER)
    );

    private final Map<ThresholdKey, QcThreshold> mThresholds;

    public ThresholdRegistry(List<QcThreshold> configurableThresholds)
    {
        validateThresholds(configurableThresholds);

        mThresholds = new LinkedHashMap<>();

        for(QcThreshold threshold : configurableThresholds)
        {
            mThresholds.put(threshold.key(), threshold);
        }
    }

    public QcThreshold getThreshold(String featureName, SampleType sampleType, QcStatusType qcStatusType)
    {
        ThresholdKey key = new ThresholdKey(featureName, sampleType, qcStatusType);

        QcThreshold threshold = mThresholds.get(key);
        if(threshold == null)
        {
            throw new IllegalArgumentException("Threshold not found: " + key);
        }

        return threshold;
    }

    public QcThreshold getThreshold(SummaryTableFeature feature, SampleType sampleType, QcStatusType qcStatusType)
    {
        return getThreshold(feature.name(), sampleType, qcStatusType);
    }

    @VisibleForTesting
    public void modifyThreshold(String featureName, SampleType sampleType, QcStatusType qcStatusType, double thresholdValue)
    {
        QcThreshold oldThreshold = getThreshold(featureName, sampleType, qcStatusType);

        QcThreshold newThreshold = new QcThreshold(featureName, sampleType, qcStatusType, oldThreshold.operator(), thresholdValue);
        mThresholds.put(newThreshold.key(), newThreshold);
    }

    @VisibleForTesting
    List<QcThreshold> getAllThresholds() { return new ArrayList<>(mThresholds.values()); }

    private static void validateThresholds(List<QcThreshold> thresholds)
    {
        Set<ThresholdDefinition> requiredDefinitions = new LinkedHashSet<>(REQUIRED_DEFINITIONS);
        Set<ThresholdDefinition> foundDefinitions = new HashSet<>();

        boolean thresholdsInvalid = false;

        for(QcThreshold threshold : thresholds)
        {
            ThresholdDefinition definition = ThresholdDefinition.from(threshold);

            if(!requiredDefinitions.contains(definition))
            {
                QC_LOGGER.error("Unknown threshold definition: {}", definition);
                thresholdsInvalid = true;
                continue;
            }

            if(!foundDefinitions.add(definition))
            {
                QC_LOGGER.error("Duplicate threshold definition: {}", definition);
                thresholdsInvalid = true;
            }
        }

        for(ThresholdDefinition requiredDefinition : requiredDefinitions)
        {
            if(!foundDefinitions.contains(requiredDefinition))
            {
                QC_LOGGER.error("Missing required threshold definition: {}", requiredDefinition);
                thresholdsInvalid = true;
            }
        }

        if(thresholdsInvalid)
        {
            throw new IllegalStateException("Invalid thresholds - see above errors");
        }
    }
}
