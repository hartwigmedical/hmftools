package com.hartwig.hmftools.qsee.threshold;

import com.hartwig.hmftools.qsee.common.SampleType;
import com.hartwig.hmftools.qsee.status.QcStatusType;
import com.hartwig.hmftools.qsee.threshold.ComparisonOperator.Direction;

public record ThresholdDefinition(
        String featureName,
        SampleType sampleType,
        QcStatusType qcStatusType,
        Direction direction
){
    public static ThresholdDefinition from(QcThreshold threshold)
    {
        return new ThresholdDefinition(threshold.featureName(), threshold.sampleType(), threshold.qcStatusType(), threshold.operator().direction());
    }
}
