package com.hartwig.hmftools.common.plot.axis

import java.math.BigDecimal
import kotlin.math.abs
import kotlin.math.ceil
import kotlin.math.floor
import kotlin.math.log10

class LinearAxis(
    val min: Double,
    val max: Double,
    val expandFraction: Double = DEFAULT_EXPAND_FRACTION
)
{
    // Expanded here rather than by lets-plot, so that layers placed in the expanded range (e.g. text) are not dropped.
    // Pass `limits` and `expand` together to the lets-plot scale
    val limits: Pair<Double, Double> = Pair(
        min - expandFraction * (max - min),
        max + expandFraction * (max - min)
    )
    val expand: List<Double> = listOf(0.0, 0.0)

    val breaks: List<Double> = calcBreaks()

    private fun calcBreaks(): List<Double>
    {
        val axisMin: Double = limits.first
        val axisMax: Double = limits.second
        val range: Double = axisMax - axisMin
        if(range == 0.0)
            return listOf(min)

        val rangeExponent: Int = floor(log10(range)).toInt()

        var bestBreaks: List<Double> = emptyList()
        var bestCountDiff: Int = Int.MAX_VALUE

        for(niceFactor in NICE_FACTORS)
        {
            for(exponent in rangeExponent - 2..rangeExponent + 1)
            {
                val step: BigDecimal = niceFactor.scaleByPowerOfTen(exponent)
                val candidateBreaks: List<Double> = breaksWithStep(step, axisMin, axisMax)
                val countDiff: Int = abs(candidateBreaks.size - TARGET_BREAK_COUNT)

                if(countDiff < bestCountDiff)
                {
                    bestBreaks = candidateBreaks
                    bestCountDiff = countDiff
                }
            }
        }

        return bestBreaks
    }

    private fun breaksWithStep(step: BigDecimal, axisMin: Double, axisMax: Double): List<Double>
    {
        val stepValue: Double = step.toDouble()
        val firstIndex: Long = ceil(axisMin / stepValue - INDEX_TOLERANCE).toLong()
        val lastIndex: Long = floor(axisMax / stepValue + INDEX_TOLERANCE).toLong()

        val breaks: List<Double> = (firstIndex..lastIndex).map { index -> (step * index.toBigDecimal()).toDouble() }

        return breaks
    }

    companion object
    {
        const val DEFAULT_EXPAND_FRACTION: Double = 0.05

        private const val TARGET_BREAK_COUNT: Int = 5
        private const val INDEX_TOLERANCE: Double = 1e-9

        private val NICE_FACTORS: List<BigDecimal> = listOf("1", "5", "2", "2.5", "4", "3").map { BigDecimal(it) }
    }
}
