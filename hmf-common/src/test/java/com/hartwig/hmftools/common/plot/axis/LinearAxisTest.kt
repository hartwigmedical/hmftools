package com.hartwig.hmftools.common.plot.axis

import org.junit.Assert.assertEquals
import org.junit.Test

class LinearAxisTest
{
    @Test
    fun canCreateNiceBreaks()
    {
        val unitRangeAxis = LinearAxis(0.0, 1.0, EXPAND_FRACTION)
        assertEquals(listOf(0.0, 0.25, 0.5, 0.75, 1.0), unitRangeAxis.breaks)

        val nonRoundMaxAxis = LinearAxis(0.0, 124.6, EXPAND_FRACTION)
        assertEquals(listOf(0.0, 30.0, 60.0, 90.0, 120.0), nonRoundMaxAxis.breaks)

        val decimalRangeAcrossZeroAxis = LinearAxis(-3.2, 4.1, EXPAND_FRACTION)
        assertEquals(listOf(-2.0, 0.0, 2.0, 4.0), decimalRangeAcrossZeroAxis.breaks)

        val narrowRangeAwayFromZeroAxis = LinearAxis(0.5, 0.52, EXPAND_FRACTION)
        assertEquals(listOf(0.5, 0.505, 0.51, 0.515, 0.52), narrowRangeAwayFromZeroAxis.breaks)

        val integerRangeAcrossZeroAxis = LinearAxis(-12.0, 18.0, EXPAND_FRACTION)
        assertEquals(listOf(-10.0, -5.0, 0.0, 5.0, 10.0, 15.0), integerRangeAcrossZeroAxis.breaks)

        val zeroRangeAxis = LinearAxis(1.0, 1.0, EXPAND_FRACTION)
        assertEquals(listOf(1.0), zeroRangeAxis.breaks)
    }

    @Test
    fun canExpandLimits()
    {
        val axis = LinearAxis(0.0, 10.0, EXPAND_FRACTION)

        assertEquals(Pair(-0.5, 10.5), axis.limits)
        assertEquals(listOf(0.0, 0.0), axis.expand)
    }

    companion object
    {
        private const val EXPAND_FRACTION: Double = 0.05
    }
}
