package com.hartwig.hmftools.qsee.threshold;

import com.hartwig.hmftools.qsee.common.SampleType;
import com.hartwig.hmftools.qsee.status.QcStatusType;

public record ThresholdKey(
        String featureName,
        SampleType sampleType,
        QcStatusType qcStatusType
){
    @Override
    public String toString()
    {
        return String.format("featureName(%s) sampleType(%s) qcStatusType(%s)", featureName, sampleType, qcStatusType);
    }
}
