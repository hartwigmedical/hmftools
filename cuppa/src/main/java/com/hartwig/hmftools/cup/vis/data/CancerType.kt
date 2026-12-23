package com.hartwig.hmftools.cup.vis.data

data class CancerType(val supertype: String, val subtype: String)
{
    companion object
    {
        private const val SUPERTYPE_SEPARATOR: String = ": "

        fun fromString(fileValue: String): CancerType
        {
            if(!fileValue.contains(SUPERTYPE_SEPARATOR))
                return CancerType(supertype = fileValue, subtype = fileValue)

            val supertype: String = fileValue.substringBefore(SUPERTYPE_SEPARATOR)
            val subtype: String = fileValue.substringAfter(SUPERTYPE_SEPARATOR)
            return CancerType(supertype, subtype)
        }
    }
}
