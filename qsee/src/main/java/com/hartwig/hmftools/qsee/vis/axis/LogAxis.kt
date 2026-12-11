package com.hartwig.hmftools.qsee.vis.axis

import java.math.BigDecimal
import kotlin.math.ceil
import kotlin.math.floor
import kotlin.math.log10
import kotlin.math.pow

object LogAxis
{
    private const val MIN_BREAK_COUNT: Int = 3
    private const val LIMITS_EXPAND_FRACTION: Double = 0.05

    private val BREAK_COEFFICIENT_SETS: List<List<Int>> = listOf(
        listOf(1),
        listOf(1, 3),
        listOf(1, 2, 5),
        listOf(1, 2, 3, 4, 5, 6, 7, 8, 9),
    )

    fun breaks(values: List<Double>): List<Double>
    {
        return breaks(values.min(), values.max())
    }

    fun breaks(min: Double, max: Double): List<Double>
    {
        // Like R scales::breaks_log(): powers of ten (1, 10, 100), then add 3x each (3, 30), then 2x and 5x, etc. until there are enough breaks

        val minExponent: Int = floor(log10(min)).toInt()
        val maxExponent: Int = ceil(log10(max)).toInt()

        var breaks: List<Double> = emptyList()
        for(coefficients in BREAK_COEFFICIENT_SETS)
        {
            breaks = candidateBreaks(coefficients, minExponent, maxExponent, min, max)
            if(breaks.size >= MIN_BREAK_COUNT)
                return breaks
        }

        return breaks
    }

    fun expandLimits(min: Double, max: Double): Pair<Double, Double>
    {
        // lets-plot applies scale expand in data space and not log space so lower end gets no padding

        val logMin: Double = log10(min)
        val logMax: Double = log10(max)
        val logExpansion: Double = LIMITS_EXPAND_FRACTION * (logMax - logMin)

        val lowerLimit: Double = 10.0.pow(logMin - logExpansion)
        val upperLimit: Double = 10.0.pow(logMax + logExpansion)

        val limits: Pair<Double, Double> = Pair(lowerLimit, upperLimit)
        return limits
    }

    private fun candidateBreaks(
        coefficients: List<Int>,
        minExponent: Int, maxExponent: Int,
        min: Double, max: Double
    ): List<Double>
    {
        val breaks: MutableList<Double> = mutableListOf()

        for(exponent in minExponent..maxExponent)
        {
            for(coefficient in coefficients)
            {
                val breakValue: Double = BigDecimal.valueOf(coefficient.toLong()).scaleByPowerOfTen(exponent).toDouble()

                val isInRange: Boolean = breakValue in min..max
                if(isInRange)
                    breaks.add(breakValue)
            }
        }

        return breaks
    }
}
