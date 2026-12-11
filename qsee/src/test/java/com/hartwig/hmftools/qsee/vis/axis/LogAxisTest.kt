package com.hartwig.hmftools.qsee.vis.axis

import org.junit.Assert.assertEquals
import org.junit.Test
import kotlin.math.pow

class LogAxisTest
{
    @Test
    fun canCreateLogBreaks()
    {
        val actualBreaks: List<List<Double>> = listOf(
            LogAxis.breaks(listOf(1.0, 50.0)),
            LogAxis.breaks(listOf(0.001, 1.0)),
        )

        val expectedBreaks: List<List<Double>> = listOf(
            listOf(1.0, 3.0, 10.0, 30.0),
            listOf(0.001, 0.01, 0.1, 1.0),
        )

        assertEquals(expectedBreaks, actualBreaks)
    }

    @Test
    fun canExpandLimitsInLogSpace()
    {
        val actualLimits: Pair<Double, Double> = LogAxis.expandLimits(1.0, 100.0)

        assertEquals(10.0.pow(-0.1), actualLimits.first, 1e-9)
        assertEquals(10.0.pow(2.1), actualLimits.second, 1e-9)
    }
}
