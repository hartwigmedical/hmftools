package com.hartwig.hmftools.cup.vis.data

enum class ClassifierGroup
{
    COMBINED,
    DNA,
    RNA;

    companion object
    {
        fun fromString(fileValue: String): ClassifierGroup = valueOf(fileValue.uppercase())
    }
}
