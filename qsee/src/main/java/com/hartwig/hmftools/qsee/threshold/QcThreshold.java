package com.hartwig.hmftools.qsee.threshold;

import com.hartwig.hmftools.qsee.common.SampleType;
import com.hartwig.hmftools.qsee.status.QcStatus;
import com.hartwig.hmftools.qsee.status.QcStatusType;

public record QcThreshold(
        String featureName,
        SampleType sampleType,
        QcStatusType qcStatusType,
        ComparisonOperator operator,
        double threshold
){
    public ThresholdKey key()
    {
        return new ThresholdKey(featureName, sampleType, qcStatusType);
    }

    public QcStatus getSampleQcStatus(double sampleValue)
    {
        boolean sampleFailsThreshold = switch(operator)
        {
            case LESS_THAN -> sampleValue < threshold;
            case LESS_THAN_OR_EQUAL -> sampleValue <= threshold;
            case GREATER_THAN_OR_EQUAL -> sampleValue >= threshold;
            case GREATER_THAN -> sampleValue > threshold;
        };

        return sampleFailsThreshold
                ? new QcStatus(qcStatusType, operator, threshold)
                : new QcStatus(QcStatusType.PASS, operator, threshold);
    }

    @Override
    public String toString()
    {
        return String.format("%s threshold(%s %s)", key(), operator.operatorString(), threshold);
    }
}
