package com.hartwig.hmftools.qsee.threshold;

import com.hartwig.hmftools.qsee.common.SampleType;
import com.hartwig.hmftools.qsee.feature.FeatureType;
import com.hartwig.hmftools.qsee.status.QcStatusType;

import org.jetbrains.annotations.Nullable;

public record ThresholdKey(
        SampleType sampleType,
        FeatureType featureType,
        @Nullable String featureName,
        QcStatusType qcStatusType
){
    @Override
    public String toString()
    {
        return String.format("sampleType(%s) featureType(%s) featureName(%s) qcStatusType(%s)",
                sampleType, featureType, featureName, qcStatusType);
    }
}
