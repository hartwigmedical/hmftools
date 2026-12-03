package com.hartwig.hmftools.qsee.feature.category;

import static org.junit.Assert.*;

import java.util.EnumMap;
import java.util.List;
import java.util.stream.Stream;

import com.hartwig.hmftools.common.metrics.BamFlagStats;
import com.hartwig.hmftools.common.metrics.BamMetricCoverage;
import com.hartwig.hmftools.common.metrics.BamMetricSummary;
import com.hartwig.hmftools.common.metrics.ImmutableBamFlagStats;
import com.hartwig.hmftools.common.metrics.ImmutableBamMetricSummary;
import com.hartwig.hmftools.common.metrics.ValueFrequency;
import com.hartwig.hmftools.common.purple.FittedPurity;
import com.hartwig.hmftools.common.purple.FittedPurityMethod;
import com.hartwig.hmftools.common.purple.FittedPurityScore;
import com.hartwig.hmftools.common.purple.Gender;
import com.hartwig.hmftools.common.purple.ImmutableFittedPurityScore;
import com.hartwig.hmftools.common.purple.ImmutablePurityContext;
import com.hartwig.hmftools.common.purple.ImmutablePurpleQC;
import com.hartwig.hmftools.common.purple.MicrosatelliteStatus;
import com.hartwig.hmftools.common.purple.PurityContext;
import com.hartwig.hmftools.common.purple.PurpleQC;
import com.hartwig.hmftools.common.purple.PurpleQCStatus;
import com.hartwig.hmftools.common.purple.RunMode;
import com.hartwig.hmftools.common.purple.TumorMutationalStatus;
import com.hartwig.hmftools.qsee.common.SampleType;
import com.hartwig.hmftools.qsee.feature.Feature;
import com.hartwig.hmftools.qsee.feature.SourceTool;
import com.hartwig.hmftools.qsee.feature.category.table.BamMetricsData;
import com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature;
import com.hartwig.hmftools.qsee.status.QcStatus;
import com.hartwig.hmftools.qsee.status.QcStatusType;
import com.hartwig.hmftools.qsee.threshold.ThresholdRegistry;
import com.hartwig.hmftools.qsee.threshold.ThresholdsFile;

import org.junit.Assert;
import org.junit.Test;

public class SummaryTablePrepTest
{
    @Test
    public void canCalcPropBasesAboveCoverage()
    {
        EnumMap<SummaryTableFeature, Feature> featuresMap = new EnumMap<>(SummaryTableFeature.class);
        BamMetricCoverage bamMetricCoverage = createTestBamMetricCoverage();
        ThresholdRegistry qcThresholds = new ThresholdRegistry(ThresholdsFile.readDefault("ILLUMINA_WGS"));
        SummaryTableBamMetricsPrep.putFeatures(featuresMap, bamMetricCoverage, SampleType.TUMOR, qcThresholds);

        assertEquals(0.9, featuresMap.get(SummaryTableFeature.COVERAGE_ABOVE_10).value(), 0.01);
        assertEquals(0.7, featuresMap.get(SummaryTableFeature.COVERAGE_ABOVE_30).value(), 0.01);
        assertEquals(0.6, featuresMap.get(SummaryTableFeature.COVERAGE_ABOVE_100).value(), 0.01);
        assertEquals(0.4, featuresMap.get(SummaryTableFeature.COVERAGE_ABOVE_250).value(), 0.01);
    }

    @Test
    public void highestFailOrWarnStatusSelected()
    {
        PurityContext purityContext = createTestPurityContext(List.of(
                PurpleQCStatus.WARN_LOW_PURITY,
                PurpleQCStatus.WARN_TINC,
                PurpleQCStatus.FAIL_TINC,
                PurpleQCStatus.WARN_CONTAMINATION
        ));

        EnumMap<PurpleQCStatus, QcStatus> qcStatusMappings = SummaryTablePurplePrep.createQcStatusMappings(purityContext.qc().status());

        QcStatus tincStatus = SummaryTablePurplePrep.getFailOrWarnQcStatus(qcStatusMappings, PurpleQCStatus.FAIL_TINC, PurpleQCStatus.WARN_TINC);
        assertEquals(QcStatusType.FAIL, tincStatus.type());

        QcStatus contaminationStatus = SummaryTablePurplePrep.getFailOrWarnQcStatus(
                qcStatusMappings, PurpleQCStatus.FAIL_CONTAMINATION, PurpleQCStatus.WARN_CONTAMINATION);
        assertEquals(QcStatusType.WARN, contaminationStatus.type());
    }

    @Test
    public void canExtractPurpleFeatures()
    {
        PurityContext purityContext = createTestPurityContext(List.of(PurpleQCStatus.PASS));

        List<Feature> features = SummaryTablePurplePrep.createFeatures(purityContext);

        List<SummaryTableFeature> expectedFeatures = Stream.of(SummaryTableFeature.values())
                .filter(f -> f.sourceTool() == SourceTool.PURPLE)
                .toList();

        assertEquals(expectedFeatures.size(), features.size());
    }

    @Test
    public void canExtractBamMetricsFeatures()
    {
        BamMetricsData bamMetricsData = new BamMetricsData(
                createTestBamMetricSummary(),
                createTestBamMetricCoverage(),
                createTestBamFlagStats(),
                List.of(),
                List.of()
        );

        ThresholdRegistry qcThresholds = new ThresholdRegistry(ThresholdsFile.readDefault("ILLUMINA_WGS"));
        List<Feature> features = SummaryTableBamMetricsPrep.createFeatures(bamMetricsData, List.of(), SampleType.TUMOR, qcThresholds);

        List<SummaryTableFeature> expectedFeatures = Stream.of(SummaryTableFeature.values())
                .filter(f -> f.sourceTool() == SourceTool.BAM_METRICS)
                .toList();

        assertEquals(expectedFeatures.size(), features.size());
    }

    private PurityContext createTestPurityContext(List<PurpleQCStatus> purpleQcStatuses)
    {
        FittedPurity fittedPurity = new FittedPurity(0.85, 1.0, 2.0, 0.95, 1.0, 0.0);

        FittedPurityScore score = ImmutableFittedPurityScore.builder()
                .minPurity(0.80)
                .maxPurity(0.90)
                .minPloidy(2.0)
                .maxPloidy(2.2)
                .minDiploidProportion(0.75)
                .maxDiploidProportion(0.85)
                .build();

        PurpleQC qc = ImmutablePurpleQC.builder()
                .status(purpleQcStatuses)
                .method(FittedPurityMethod.NORMAL)
                .copyNumberSegments(100)
                .unsupportedCopyNumberSegments(1)
                .purity(0.85)
                .amberGender(Gender.FEMALE)
                .cobaltGender(Gender.FEMALE)
                .deletedGenes(10)
                .contamination(0.01)
                .lohPercent(0.01)
                .amberMeanDepth(100)
                .tincLevel(0.1)
                .build();

        return ImmutablePurityContext.builder()
                .gender(Gender.FEMALE)
                .runMode(RunMode.TUMOR_GERMLINE)
                .targeted(false)
                .bestFit(fittedPurity)
                .method(FittedPurityMethod.NORMAL)
                .score(score)
                .qc(qc)
                .polyClonalProportion(0.1)
                .wholeGenomeDuplication(false)
                .microsatelliteIndelsPerMb(1.0)
                .tumorMutationalBurdenPerMb(10.0)
                .tumorMutationalLoad(1000)
                .svTumorMutationalBurden(10)
                .microsatelliteStatus(MicrosatelliteStatus.MSS)
                .tumorMutationalLoadStatus(TumorMutationalStatus.HIGH)
                .tumorMutationalBurdenStatus(TumorMutationalStatus.HIGH)
                .build();
    }

    private BamMetricSummary createTestBamMetricSummary()
    {
        return ImmutableBamMetricSummary.builder()
                .totalRegionBases(1_000_000_000L)
                .totalReads(10_000_000L)
                .duplicateReads(1_000_000L)
                .dualStrandReads(1_000_000L)
                .meanCoverage(100.0)
                .sdCoverage(10.0)
                .medianCoverage(100)
                .madCoverage(10)
                .lowMapQualPercent(0.01)
                .duplicatePercent(0.01)
                .unmappedPercent(0.01)
                .lowBaseQualPercent(0.01)
                .overlappingReadPercent(0.01)
                .cappedCoveragePercent(0.01)
                .coverageLevels(List.of(30, 60, 100))
                .coveragePercents(List.of(0.95, 0.90, 0.85))
                .offTargetReads(0)
                .build();
    }

    private BamMetricCoverage createTestBamMetricCoverage()
    {
        List<ValueFrequency> coverageData = List.of(
                new ValueFrequency(5, 1000),
                new ValueFrequency(10, 1000),
                new ValueFrequency(20, 1000),
                new ValueFrequency(50, 1000),
                new ValueFrequency(100, 1000),
                new ValueFrequency(200, 1000),
                new ValueFrequency(500, 1000),
                new ValueFrequency(1000, 1000),
                new ValueFrequency(2000, 1000),
                new ValueFrequency(5000, 1000)
        );

        return new BamMetricCoverage(coverageData);
    }

    private BamFlagStats createTestBamFlagStats()
    {
        return ImmutableBamFlagStats.builder()
                .uniqueReadCount(0)
                .secondaryCount(0)
                .supplementaryCount(0)
                .duplicateProportion(0.0)
                .mappedProportion(0.0)
                .pairedInSequencingProportion(0.0)
                .properlyPairedProportion(0.0)
                .withItselfAndMateMappedProportion(0.0)
                .singletonProportion(0.0)
                .build();
    }
}
