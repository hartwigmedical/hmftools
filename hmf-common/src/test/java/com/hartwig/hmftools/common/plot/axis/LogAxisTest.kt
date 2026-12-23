package com.hartwig.hmftools.common.plot.axis

import org.junit.Assert.assertEquals
import org.junit.Test
import kotlin.math.pow

class LogAxisTest
{
    @Test
    fun canCreateNiceBreaks()
    {
        val needsThreesAxis = LogAxis(1.0, 50.0, EXPAND_FRACTION, MIN_BREAK_COUNT)
        assertEquals(listOf(1.0, 3.0, 10.0, 30.0), needsThreesAxis.breaks)

        val belowOneAxis = LogAxis(0.001, 1.0, EXPAND_FRACTION, MIN_BREAK_COUNT)
        assertEquals(listOf(0.001, 0.01, 0.1, 1.0), belowOneAxis.breaks)

        val breaksInExpandedRangeAxis = LogAxis(1.1, 95.0, EXPAND_FRACTION, MIN_BREAK_COUNT)
        assertEquals(listOf(1.0, 10.0, 100.0), breaksInExpandedRangeAxis.breaks)
    }

    @Test
    fun canExpandLimits()
    {
        val actualLimits: Pair<Double, Double> = LogAxis(1.0, 100.0, EXPAND_FRACTION).limits

        assertEquals(10.0.pow(-0.1), actualLimits.first, 1e-9)
        assertEquals(10.0.pow(2.1), actualLimits.second, 1e-9)
    }

    companion object
    {
        private const val EXPAND_FRACTION: Double = 0.05
        private const val MIN_BREAK_COUNT: Int = 3
    }
}
