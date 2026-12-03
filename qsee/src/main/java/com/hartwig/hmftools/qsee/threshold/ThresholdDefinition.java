package com.hartwig.hmftools.qsee.threshold;

import com.hartwig.hmftools.qsee.common.SampleType;
import com.hartwig.hmftools.qsee.status.QcStatusType;

public record ThresholdDefinition(
        String featureName,
        SampleType sampleType,
        QcStatusType qcStatusType,
        ComparisonOperator operator
){
    public static ThresholdDefinition from(QcThreshold threshold)
    {
        return new ThresholdDefinition(threshold.featureName(), threshold.sampleType(), threshold.qcStatusType(), threshold.operator());
    }
}
