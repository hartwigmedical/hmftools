package com.hartwig.hmftools.common.plot.axis

import java.math.BigDecimal
import kotlin.math.ceil
import kotlin.math.floor
import kotlin.math.log10
import kotlin.math.pow

class LogAxis(
    val min: Double,
    val max: Double,
    val expandFraction: Double = LinearAxis.DEFAULT_EXPAND_FRACTION,
    val minBreakCount: Int = DEFAULT_MIN_BREAK_COUNT
)
{
    // lets-plot applies scale expand in data space and not log space, so the lower end gets no padding.
    // Limits are therefore expanded in log space here and lets-plot's expand is turned off
    val limits: Pair<Double, Double> = expandInLogSpace()
    val expand: List<Double> = listOf(0.0, 0.0)

    val breaks: List<Double> = calcBreaks()

    private fun expandInLogSpace(): Pair<Double, Double>
    {
        val logMin: Double = log10(min)
        val logMax: Double = log10(max)
        val logExpansion: Double = expandFraction * (logMax - logMin)

        val expandedLimits: Pair<Double, Double> = Pair(
            10.0.pow(logMin - logExpansion),
            10.0.pow(logMax + logExpansion)
        )

        return expandedLimits
    }

    private fun calcBreaks(): List<Double>
    {
        // Powers of ten (1, 10, 100), then add 3x each (3, 30), then 2x and 5x, etc. until there are enough breaks

        val axisMin: Double = limits.first
        val axisMax: Double = limits.second

        val minExponent: Int = floor(log10(axisMin)).toInt()
        val maxExponent: Int = ceil(log10(axisMax)).toInt()

        var breaks: List<Double> = emptyList()
        for(coefficients in BREAK_COEFFICIENT_SETS)
        {
            breaks = candidateBreaks(coefficients, minExponent, maxExponent, axisMin, axisMax)
            if(breaks.size >= minBreakCount)
                return breaks
        }

        return breaks
    }

    private fun candidateBreaks(
        coefficients: List<Int>,
        minExponent: Int, maxExponent: Int,
        axisMin: Double, axisMax: Double
    ): List<Double>
    {
        val breaks: MutableList<Double> = mutableListOf()

        for(exponent in minExponent..maxExponent)
        {
            for(coefficient in coefficients)
            {
                val breakValue: Double = BigDecimal.valueOf(coefficient.toLong()).scaleByPowerOfTen(exponent).toDouble()

                val isInRange: Boolean = breakValue in axisMin..axisMax
                if(isInRange)
                    breaks.add(breakValue)
            }
        }

        return breaks
    }

    companion object
    {
        private const val DEFAULT_MIN_BREAK_COUNT: Int = 3

        private val BREAK_COEFFICIENT_SETS: List<List<Int>> = listOf(
            listOf(1),
            listOf(1, 3),
            listOf(1, 2, 5),
            listOf(1, 2, 3, 4, 5, 6, 7, 8, 9),
        )
    }
}
