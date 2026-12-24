package com.hartwig.hmftools.cup.vis.data

enum class DataType
{
    PROB,
    CV_PERFORMANCE,
    FEAT_CONTRIB,
    SIG_QUANTILE;

    companion object
    {
        fun fromString(fileValue: String): DataType = valueOf(fileValue.uppercase())
    }
}
