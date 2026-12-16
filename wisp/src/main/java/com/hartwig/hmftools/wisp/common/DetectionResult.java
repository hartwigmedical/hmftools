package com.hartwig.hmftools.wisp.common;

import static com.hartwig.hmftools.wisp.variant.PurityCalcData.CALC_NO_SET;

public enum DetectionResult
{
    NA,
    TRUE,
    FALSE;

    public static DetectionResult calcDetectionResult(double estimatedPurity, double limitOfDetection)
    {
        if(limitOfDetection >= 1 || limitOfDetection == CALC_NO_SET)
            return DetectionResult.NA;

        return estimatedPurity > limitOfDetection ? DetectionResult.TRUE : DetectionResult.FALSE;
    }

}
