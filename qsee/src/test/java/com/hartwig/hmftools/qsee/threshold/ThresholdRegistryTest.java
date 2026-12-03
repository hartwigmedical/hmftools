package com.hartwig.hmftools.qsee.threshold;

import static com.hartwig.hmftools.qsee.common.QseeConstants.QC_LOGGER;

import static org.junit.Assert.assertEquals;

import com.google.common.io.Resources;
import com.hartwig.hmftools.qsee.common.SampleType;
import com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature;
import com.hartwig.hmftools.qsee.status.QcStatusType;

import org.apache.logging.log4j.Level;
import org.apache.logging.log4j.core.config.Configurator;
import org.junit.Test;

public class ThresholdRegistryTest
{
    private static final String TEST_THRESHOLD_OVERRIDES_FILE = Resources.getResource("threshold_overrides.tsv").getPath();

    public ThresholdRegistryTest(){ Configurator.setLevel(QC_LOGGER.getName(), Level.DEBUG); }

    @Test
    public void canOverrideThresholdsFromFile()
    {
        ThresholdRegistry thresholds = ThresholdOverridesFile.read(TEST_THRESHOLD_OVERRIDES_FILE, false);

        ThresholdKey key;
        QcThreshold expectedThreshold;

        key = new ThresholdKey(SummaryTableFeature.MAPPED_PROPORTION.name(), SampleType.TUMOR, QcStatusType.FAIL);

        expectedThreshold = new QcThreshold(key.featureName(), key.sampleType(), key.qcStatusType(), ComparisonOperator.LESS_THAN, Double.NEGATIVE_INFINITY);
        assertEquals(thresholds.getThreshold(key), expectedThreshold);

        key = new ThresholdKey(SummaryTableFeature.LOW_MAP_QUAL.name(), SampleType.TUMOR, QcStatusType.WARN);
        expectedThreshold = new QcThreshold(key.featureName(), key.sampleType(), key.qcStatusType(), ComparisonOperator.GREATER_THAN, Double.NaN);
        assertEquals(thresholds.getThreshold(key), expectedThreshold);
    }
}
