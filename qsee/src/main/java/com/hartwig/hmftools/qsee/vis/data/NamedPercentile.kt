package com.hartwig.hmftools.qsee.vis.data

import com.hartwig.hmftools.qsee.cohort.CohortPercentilesFile.COL_PERCENTILE_DELIM
import com.hartwig.hmftools.qsee.cohort.CohortPercentilesFile.COL_PERCENTILE_PREFIX

enum class NamedPercentile(percentile: Int)
{
    MIN(5),
    LOWER(25),
    MID(50),
    UPPER(75),
    MAX(95);

    val columnName = COL_PERCENTILE_PREFIX + COL_PERCENTILE_DELIM + percentile
}
