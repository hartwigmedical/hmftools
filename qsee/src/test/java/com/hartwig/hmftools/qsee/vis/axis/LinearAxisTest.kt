package com.hartwig.hmftools.qsee.vis.axis

import org.junit.Assert.assertEquals
import org.junit.Test

class LinearAxisTest
{
    @Test
    fun canCreatePrettyBreaks()
    {
        val actualBreaks: List<List<Double>> = listOf(
            LinearAxis.breaks(listOf(-7.0, 7.0)),
            LinearAxis.breaks(listOf(0.0, 0.1)),
            LinearAxis.breaks(listOf(1.0)),
        )

        val expectedBreaks: List<List<Double>> = listOf(
            listOf(-10.0, -5.0, 0.0, 5.0, 10.0),
            listOf(0.0, 0.02, 0.04, 0.06, 0.08, 0.1),
            listOf(1.0),
        )

        assertEquals(expectedBreaks, actualBreaks)
    }
}
