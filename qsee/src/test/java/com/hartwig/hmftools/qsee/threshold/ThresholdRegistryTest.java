package com.hartwig.hmftools.qsee.threshold;

import static com.hartwig.hmftools.qsee.threshold.ComparisonOperator.Direction.GREATER;
import static com.hartwig.hmftools.qsee.threshold.ComparisonOperator.GREATER_THAN;
import static com.hartwig.hmftools.qsee.threshold.ComparisonOperator.GREATER_THAN_OR_EQUAL;
import static com.hartwig.hmftools.qsee.threshold.ComparisonOperator.LESS_THAN;
import static com.hartwig.hmftools.qsee.threshold.ComparisonOperator.LESS_THAN_OR_EQUAL;

import static org.junit.Assert.assertThrows;

import java.util.List;

import com.hartwig.hmftools.qsee.common.SampleType;
import com.hartwig.hmftools.qsee.status.QcStatusType;

import org.junit.Test;

public class ThresholdRegistryTest
{
    private static final String THRESHOLD_VALUE_COLUMN = "ILLUMINA_WGS";

    @Test
    public void invalidThresholdsThrow()
    {
        List<QcThreshold> thresholdsWithDuplicate = ThresholdsFile.readDefault(THRESHOLD_VALUE_COLUMN).getAllThresholds();
        thresholdsWithDuplicate.add(thresholdsWithDuplicate.get(0));
        assertThrows(IllegalStateException.class, () -> new ThresholdRegistry(thresholdsWithDuplicate));

        List<QcThreshold> thresholdsWithMissing = ThresholdsFile.readDefault(THRESHOLD_VALUE_COLUMN).getAllThresholds();
        thresholdsWithMissing.remove(0);
        assertThrows(IllegalStateException.class, () -> new ThresholdRegistry(thresholdsWithMissing));

        List<QcThreshold> thresholdsWithUnknown = ThresholdsFile.readDefault(THRESHOLD_VALUE_COLUMN).getAllThresholds();
        QcThreshold unknownThreshold = new QcThreshold("UNKNOWN_FEATURE", SampleType.TUMOR, QcStatusType.WARN, GREATER_THAN, 0.1);
        thresholdsWithUnknown.add(unknownThreshold);
        assertThrows(IllegalStateException.class, () -> new ThresholdRegistry(thresholdsWithUnknown));

        List<QcThreshold> thresholdsWithWrongDirection = ThresholdsFile.readDefault(THRESHOLD_VALUE_COLUMN).getAllThresholds();
        QcThreshold thresholdWrongDirection = withReverseOperator(thresholdsWithWrongDirection.get(0));
        thresholdsWithWrongDirection.set(0, thresholdWrongDirection);
        assertThrows(IllegalStateException.class, () -> new ThresholdRegistry(thresholdsWithWrongDirection));
    }

    @Test
    public void strictAndInclusiveOperatorsAccepted()
    {
        List<QcThreshold> thresholds = ThresholdsFile.readDefault(THRESHOLD_VALUE_COLUMN).getAllThresholds();

        thresholds.replaceAll(ThresholdRegistryTest::withStrictOperator);
        new ThresholdRegistry(thresholds);

        thresholds.replaceAll(ThresholdRegistryTest::withInclusiveOperator);
        new ThresholdRegistry(thresholds);
    }

    private static QcThreshold withOperator(QcThreshold threshold, ComparisonOperator operator)
    {
        return new QcThreshold(threshold.featureName(), threshold.sampleType(), threshold.qcStatusType(), operator, threshold.threshold());
    }

    private static QcThreshold withReverseOperator(QcThreshold threshold)
    {
        return withOperator(threshold, threshold.operator().direction() == GREATER ? LESS_THAN : GREATER_THAN);
    }

    private static QcThreshold withStrictOperator(QcThreshold threshold)
    {
        return withOperator(threshold, threshold.operator().direction() == GREATER ? GREATER_THAN : LESS_THAN);
    }

    private static QcThreshold withInclusiveOperator(QcThreshold threshold)
    {
        return withOperator(threshold, threshold.operator().direction() == GREATER ? GREATER_THAN_OR_EQUAL : LESS_THAN_OR_EQUAL);
    }
}
