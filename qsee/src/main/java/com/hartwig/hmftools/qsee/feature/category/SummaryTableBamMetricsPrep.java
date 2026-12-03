package com.hartwig.hmftools.qsee.feature.category;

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
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.putFeature;

import java.io.IOException;
import java.util.EnumMap;
import java.util.List;

import com.google.common.annotations.VisibleForTesting;
import com.hartwig.hmftools.common.metrics.BamFlagStats;
import com.hartwig.hmftools.common.metrics.BamMetricCoverage;
import com.hartwig.hmftools.common.metrics.BamMetricSummary;
import com.hartwig.hmftools.common.metrics.ExonDepth;
import com.hartwig.hmftools.common.metrics.ValueFrequency;
import com.hartwig.hmftools.qsee.QseeConfig;
import com.hartwig.hmftools.qsee.common.ReportableGenes;
import com.hartwig.hmftools.qsee.common.SampleType;
import com.hartwig.hmftools.qsee.coverage.ExonCoverageQc;
import com.hartwig.hmftools.qsee.feature.CategoryPrep;
import com.hartwig.hmftools.qsee.feature.CategoryPrepTask;
import com.hartwig.hmftools.qsee.feature.Feature;
import com.hartwig.hmftools.qsee.feature.SourceTool;
import com.hartwig.hmftools.qsee.feature.category.table.BamMetricsData;
import com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature;
import com.hartwig.hmftools.qsee.status.QcStatus;
import com.hartwig.hmftools.qsee.status.QcStatusType;
import com.hartwig.hmftools.qsee.threshold.QcThreshold;
import com.hartwig.hmftools.qsee.threshold.ThresholdRegistry;

import org.jetbrains.annotations.NotNull;
import org.jetbrains.annotations.Nullable;

public class SummaryTableBamMetricsPrep implements CategoryPrep
{
    private final QseeConfig mConfig;

    private static final SourceTool SOURCE_TOOL = SourceTool.BAM_METRICS;

    public SummaryTableBamMetricsPrep(QseeConfig config) { mConfig = config; }

    public SourceTool sourceTool() { return SOURCE_TOOL; }
    public PrepCategory category() { return PrepCategory.SUMMARY_TABLE_BAM_METRICS; }

    private static void putFeatures(
            EnumMap<SummaryTableFeature, Feature> featuresMap,
            BamMetricSummary bamMetricSummary,
            SampleType sampleType,
            ThresholdRegistry qcThresholds
    ){
        if(bamMetricSummary == null)
            return;

        putFeature(featuresMap, MEAN_COVERAGE, bamMetricSummary.meanCoverage(),
                qcThresholds.getThreshold(sampleType, MEAN_COVERAGE, QcStatusType.WARN));

        putFeature(featuresMap, LOW_MAP_QUAL, bamMetricSummary.lowMapQualPercent(),
                qcThresholds.getThreshold(sampleType, LOW_MAP_QUAL, QcStatusType.WARN));

        putFeature(featuresMap, LOW_BASE_QUAL, bamMetricSummary.lowBaseQualPercent(),
                qcThresholds.getThreshold(sampleType, LOW_BASE_QUAL, QcStatusType.WARN));

        putFeature(featuresMap, DUPLICATE_READS, (double) bamMetricSummary.duplicateReads() / bamMetricSummary.totalReads(),
                qcThresholds.getThreshold(sampleType, DUPLICATE_READS, QcStatusType.WARN));

        putFeature(featuresMap, DUAL_STRAND_READS, (double) bamMetricSummary.dualStrandReads() / bamMetricSummary.totalReads(),
                qcThresholds.getThreshold(sampleType, DUAL_STRAND_READS, QcStatusType.WARN));
    }

    @VisibleForTesting
    static void putFeatures(
            EnumMap<SummaryTableFeature, Feature> featuresMap,
            BamMetricCoverage bamMetricCoverage,
            SampleType sampleType,
            ThresholdRegistry qcThresholds
    ){
        if(bamMetricCoverage == null)
            return;

        List<SummaryTableFeature> coverageAboveXFeatures = List.of(
                COVERAGE_ABOVE_10, COVERAGE_ABOVE_20, COVERAGE_ABOVE_30, COVERAGE_ABOVE_60, COVERAGE_ABOVE_100, COVERAGE_ABOVE_250);

        for(SummaryTableFeature coverageAboveXFeature : coverageAboveXFeatures)
        {
            int coverageThreshold = switch(coverageAboveXFeature)
            {
                case COVERAGE_ABOVE_10 -> 10;
                case COVERAGE_ABOVE_20 -> 20;
                case COVERAGE_ABOVE_30 -> 30;
                case COVERAGE_ABOVE_60 -> 60;
                case COVERAGE_ABOVE_100 -> 100;
                case COVERAGE_ABOVE_250 -> 250;
                default -> throw new IllegalStateException("Unexpected min coverage feature: " + coverageAboveXFeature);
            };

            List<ValueFrequency> coverageBaseCounts = bamMetricCoverage.Coverage;

            long totalBases = coverageBaseCounts.stream().mapToLong(x -> x.Count).sum();

            long basesAboveCoverage = coverageBaseCounts.stream()
                    .filter(x -> x.Value >= coverageThreshold)
                    .mapToLong(x -> x.Count)
                    .sum();

            double propBasesAboveCoverage = (double) basesAboveCoverage / totalBases;

            QcThreshold qcThreshold = qcThresholds.getThreshold(sampleType, coverageAboveXFeature, QcStatusType.WARN);
            QcStatus qcStatus = qcThreshold.getSampleQcStatus(propBasesAboveCoverage);

            putFeature(featuresMap, coverageAboveXFeature, propBasesAboveCoverage, qcStatus);
        }
    }

    private static void putFeatures(
            EnumMap<SummaryTableFeature, Feature> featuresMap,
            BamFlagStats bamFlagStats,
            SampleType sampleType,
            ThresholdRegistry qcThresholds
    ){
        if(bamFlagStats == null)
            return;

        QcStatus qcStatus = qcThresholds
                .getThreshold(sampleType, MAPPED_PROPORTION, QcStatusType.FAIL)
                .getSampleQcStatus(bamFlagStats.mappedProportion());

        putFeature(featuresMap, MAPPED_PROPORTION, bamFlagStats.mappedProportion(), qcStatus);
    }

    private static void putFeatures(
            EnumMap<SummaryTableFeature, Feature> featuresMap,
            @Nullable List<ExonCoverageQc> coverageQcPerExon,
            SampleType sampleType,
            ThresholdRegistry qcThresholds
    ){
        if(coverageQcPerExon == null)
            return;

        putFeature(featuresMap, LOW_COVERAGE_EXONS, ExonCoverageQc.calcLowCoverageExonProportion(coverageQcPerExon),
                qcThresholds.getThreshold(sampleType, LOW_COVERAGE_EXONS, QcStatusType.WARN));
    }

    @VisibleForTesting
    static List<Feature> createFeatures(
            BamMetricsData bamMetricsData,
            @Nullable List<ExonCoverageQc> coverageQcPerExon,
            SampleType sampleType,
            ThresholdRegistry qcThresholds
    ){
        EnumMap<SummaryTableFeature, Feature> featuresMap = new EnumMap<>(SummaryTableFeature.class);

        putFeatures(featuresMap, bamMetricsData.bamMetricSummary(), sampleType, qcThresholds);
        putFeatures(featuresMap, bamMetricsData.bamMetricCoverage(), sampleType, qcThresholds);
        putFeatures(featuresMap, bamMetricsData.bamFlagStats(), sampleType, qcThresholds);
        putFeatures(featuresMap, coverageQcPerExon, sampleType, qcThresholds);

        return featuresMap.values().stream().toList();
    }

    @Nullable
    private List<ExonCoverageQc> calcCoverageQcPerExon(String sampleId, SampleType sampleType, @Nullable List<ExonDepth> exonDepths)
    {
        if(exonDepths == null)
            return null;

        List<String> reportableGenes = ReportableGenes.forSampleType(mConfig.DriverGenes, sampleType);

        return ExonCoverageQc.fromExonDepths(sampleId, sampleType, exonDepths, mConfig.ExcludedExons, reportableGenes, mConfig.QcThresholds, mConfig.LodMinAltReads);
    }

    @Override
    public List<Feature> extractSampleData(String sampleId, @NotNull SampleType sampleType) throws IOException
    {
        BamMetricsData bamMetricsData = new BamMetricsData(mConfig, sampleId, sampleType);

        if(!bamMetricsData.missingInputPaths().isEmpty())
        {
            CategoryPrepTask.missingInputFilesError(
                    mConfig.AllowMissingInput, this, sampleType, bamMetricsData.formMissingInputsString());
        }

        List<ExonCoverageQc> coverageQcPerExon = calcCoverageQcPerExon(sampleId, sampleType, bamMetricsData.exonDepths());

        List<Feature> features = createFeatures(bamMetricsData, coverageQcPerExon, sampleType, mConfig.QcThresholds);

        return features;
    }

}
