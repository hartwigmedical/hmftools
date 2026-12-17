package com.hartwig.hmftools.common.plot.axis

import org.junit.Assert.assertEquals
import org.junit.Test

class AxisLabelsTest
{
    @Test
    fun canCreateSignedLabels()
    {
        val breaks: List<Double> = listOf(-1.0, 0.0, 1.5)
        val actualLabels: List<String> = AxisLabels.signed(breaks)
        val expectedLabels: List<String> = listOf("-1", "0", "+1.5")

        assertEquals(expectedLabels, actualLabels)
    }

    @Test
    fun canCreateAbsPercentLabels()
    {
        val breaks: List<Double> = listOf(-0.1, 0.1, 0.07)
        val actualLabels: List<String> = AxisLabels.absPercent(breaks)
        val expectedLabels: List<String> = listOf("10%", "10%", "7%")

        assertEquals(expectedLabels, actualLabels)
    }
}
