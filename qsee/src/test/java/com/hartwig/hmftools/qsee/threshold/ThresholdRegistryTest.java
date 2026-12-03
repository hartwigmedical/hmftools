package com.hartwig.hmftools.qsee.threshold;

import static org.junit.Assert.assertThrows;

import java.util.List;

import com.hartwig.hmftools.qsee.common.SampleType;
import com.hartwig.hmftools.qsee.status.QcStatusType;

import org.junit.Test;

public class ThresholdRegistryTest
{
    @Test
    public void invalidThresholdsThrow()
    {
        List<QcThreshold> thresholdsDuplicateKey = ThresholdsFile.readDefault("ILLUMINA_WGS").getAllThresholds();
        thresholdsDuplicateKey.add(thresholdsDuplicateKey.get(0));
        assertThrows(IllegalStateException.class, () -> new ThresholdRegistry(thresholdsDuplicateKey));

        List<QcThreshold> thresholdsMissingKey = ThresholdsFile.readDefault("ILLUMINA_WGS").getAllThresholds();
        thresholdsMissingKey.remove(0);
        assertThrows(IllegalStateException.class, () -> new ThresholdRegistry(thresholdsMissingKey));

        List<QcThreshold> thresholdsUnknownKey = ThresholdsFile.readDefault("ILLUMINA_WGS").getAllThresholds();
        thresholdsUnknownKey.add(new QcThreshold("UNKNOWN_FEATURE", SampleType.TUMOR, QcStatusType.WARN, ComparisonOperator.GREATER_THAN, 0.1));
        assertThrows(IllegalStateException.class, () -> new ThresholdRegistry(thresholdsUnknownKey));
    }
}
