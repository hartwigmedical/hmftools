package com.hartwig.hmftools.qsee.threshold;

import static com.hartwig.hmftools.qsee.common.QseeConstants.QC_LOGGER;
import static com.hartwig.hmftools.qsee.common.SampleType.NORMAL;
import static com.hartwig.hmftools.qsee.common.SampleType.TUMOR;
import static com.hartwig.hmftools.qsee.coverage.ExonCoverageQc.LOD_VAF;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.DUAL_STRAND_READS;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.DUPLICATE_READS;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.LOW_BASE_QUAL;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.LOW_COVERAGE_EXONS;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.LOW_MAP_QUAL;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.MAPPED_PROPORTION;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.MEAN_COVERAGE;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.COVERAGE_ABOVE_10;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.COVERAGE_ABOVE_100;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.COVERAGE_ABOVE_20;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.COVERAGE_ABOVE_250;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.COVERAGE_ABOVE_30;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.COVERAGE_ABOVE_60;
import static com.hartwig.hmftools.qsee.status.QcStatusType.FAIL;
import static com.hartwig.hmftools.qsee.status.QcStatusType.WARN;
import static com.hartwig.hmftools.qsee.threshold.ComparisonOperator.GREATER_THAN;
import static com.hartwig.hmftools.qsee.threshold.ComparisonOperator.LESS_THAN;

import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.NoSuchElementException;

import com.google.common.annotations.VisibleForTesting;
import com.hartwig.hmftools.qsee.common.SampleType;
import com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature;
import com.hartwig.hmftools.qsee.status.QcStatusType;

public final class ThresholdRegistry
{
    private final Map<ThresholdKey, QcThreshold> mThresholds;

    private static final double THRESHOLD_NOT_SET = Double.NaN;

    ThresholdRegistry(Map<ThresholdKey, QcThreshold> thresholds)
    {
        mThresholds = thresholds;
    }

    static ThresholdRegistry createEmptyModifiable()
    {
        return new ThresholdRegistry(new LinkedHashMap<>());
    }

    ThresholdRegistry freeze()
    {
        return new ThresholdRegistry(Collections.unmodifiableMap(mThresholds));
    }

    public static ThresholdRegistry createDefault(boolean targetedMode)
    {
        return createEmptyModifiable().setDefaults(targetedMode).freeze();
    }

    @VisibleForTesting
    public static ThresholdRegistry createWithoutThresholds()
    {
        ThresholdRegistry thresholdRegistry = createEmptyModifiable().setDefaults(false);
        for(QcThreshold threshold : thresholdRegistry.mThresholds.values())
        {
            ThresholdKey key = threshold.key();
            QcThreshold noQcThreshold = new QcThreshold(
                    key.featureName(), key.sampleType(), key.qcStatusType(), threshold.operator(), THRESHOLD_NOT_SET);
            thresholdRegistry.mThresholds.put(key, noQcThreshold);
        }

        return thresholdRegistry.freeze();
    }

    ThresholdRegistry setDefaults(boolean targetedMode)
    {
        QC_LOGGER.info("Using default QC thresholds for {} mode", targetedMode ? "targeted" : "WGS");

        setCommonThreshold(MAPPED_PROPORTION.name(), FAIL, LESS_THAN, 0.95);
        setCommonThreshold(LOW_MAP_QUAL.name(), WARN, GREATER_THAN, 0.05);
        setCommonThreshold(LOW_BASE_QUAL.name(), WARN, GREATER_THAN, 0.05);
        setCommonThreshold(DUPLICATE_READS.name(), WARN, GREATER_THAN, chooseThreshold(0.3, 0.99, targetedMode));
        setCommonThreshold(DUAL_STRAND_READS.name(), WARN, GREATER_THAN, chooseThreshold(0.5, THRESHOLD_NOT_SET, targetedMode));

        setThreshold(TUMOR, MEAN_COVERAGE.name(), WARN, LESS_THAN, 70);
        setThreshold(TUMOR, COVERAGE_ABOVE_10.name(), WARN, LESS_THAN, chooseThreshold(0.9, 0.99, targetedMode));
        setThreshold(TUMOR, COVERAGE_ABOVE_20.name(), WARN, LESS_THAN, chooseThreshold(0.9, 0.99, targetedMode));
        setThreshold(TUMOR, COVERAGE_ABOVE_30.name(), WARN, LESS_THAN, chooseThreshold(0.9, 0.99, targetedMode));
        setThreshold(TUMOR, COVERAGE_ABOVE_60.name(), WARN, LESS_THAN, chooseThreshold(0.8, 0.99, targetedMode));
        setThreshold(TUMOR, COVERAGE_ABOVE_100.name(), WARN, LESS_THAN, chooseThreshold(0.1, 0.99, targetedMode));
        setThreshold(TUMOR, COVERAGE_ABOVE_250.name(), WARN, LESS_THAN, chooseThreshold(THRESHOLD_NOT_SET, 0.99, targetedMode));

        setThreshold(NORMAL, MEAN_COVERAGE.name(), WARN, LESS_THAN, 20);
        setThreshold(NORMAL, COVERAGE_ABOVE_10.name(), WARN, LESS_THAN, 0.9);
        setThreshold(NORMAL, COVERAGE_ABOVE_20.name(), WARN, LESS_THAN, 0.8);
        setThreshold(NORMAL, COVERAGE_ABOVE_30.name(), WARN, LESS_THAN, 0.4);
        setThreshold(NORMAL, COVERAGE_ABOVE_60.name(), WARN, LESS_THAN, THRESHOLD_NOT_SET);
        setThreshold(NORMAL, COVERAGE_ABOVE_100.name(), WARN, LESS_THAN, THRESHOLD_NOT_SET);
        setThreshold(NORMAL, COVERAGE_ABOVE_250.name(), WARN, LESS_THAN, THRESHOLD_NOT_SET);

        setCommonThreshold(LOW_COVERAGE_EXONS.name(), WARN, GREATER_THAN, 0.1);

        setThreshold(TUMOR, LOD_VAF, WARN, GREATER_THAN, chooseThreshold(0.1, 0.05, targetedMode));
        setThreshold(NORMAL, LOD_VAF, WARN, GREATER_THAN, 0.3);

        return this;
    }

    private void setThreshold(
            SampleType sampleType, String featureName, QcStatusType qcStatusType,
            ComparisonOperator operator, double thresholdValue
    ){
        QcThreshold threshold = new QcThreshold(featureName, sampleType, qcStatusType, operator, thresholdValue);
        mThresholds.put(threshold.key(), threshold);
    }

    private void setCommonThreshold(
            String featureName, QcStatusType qcStatusType,
            ComparisonOperator operator, double thresholdValue
    ){
        setThreshold(TUMOR, featureName, qcStatusType, operator, thresholdValue);
        setThreshold(NORMAL, featureName, qcStatusType, operator, thresholdValue);
    }

    private static double chooseThreshold(double wgs, double targeted, boolean targetedMode)
    {
        return targetedMode ? targeted : wgs;
    }

    boolean containsKey(ThresholdKey key) { return mThresholds.containsKey(key); }
    void overrideThreshold(ThresholdKey key, QcThreshold threshold) { mThresholds.put(key, threshold); }

    QcThreshold getThreshold(ThresholdKey key, boolean requireFrozen)
    {
        if(!mThresholds.containsKey(key))
        {
            throw new NoSuchElementException(String.format("No threshold defined for %s", key));
        }

        return mThresholds.get(key);
    }

    public QcThreshold getThreshold(ThresholdKey key)
    {
        return getThreshold(key, true);
    }

    public QcThreshold getThreshold(String featureName, SampleType sampleType, QcStatusType qcStatusType)
    {
        return getThreshold(new ThresholdKey(featureName, sampleType, qcStatusType));
    }

    public QcThreshold getThreshold(SummaryTableFeature feature, SampleType sampleType, QcStatusType qcStatusType)
    {
        return getThreshold(feature.name(), sampleType, qcStatusType);
    }

    public List<QcThreshold> getAll(){ return mThresholds.values().stream().toList(); }
}
