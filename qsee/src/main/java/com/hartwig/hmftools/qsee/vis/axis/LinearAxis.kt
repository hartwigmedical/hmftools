package com.hartwig.hmftools.qsee.vis.axis

import java.math.BigDecimal
import kotlin.math.ceil
import kotlin.math.floor
import kotlin.math.log10

object LinearAxis
{
    private const val TARGET_BREAK_COUNT: Int = 5

    fun breaks(values: List<Double>): List<Double>
    {
        return breaks(values.min(), values.max())
    }

    fun breaks(min: Double, max: Double): List<Double>
    {
        val range: Double = max - min
        if(range == 0.0)
            return listOf(min)

        val step: BigDecimal = roundUpToNiceStep(range / TARGET_BREAK_COUNT)
        val stepValue: Double = step.toDouble()

        val firstIndex: Long = floor(min / stepValue).toLong()
        val lastIndex: Long = ceil(max / stepValue).toLong()

        val breaks: MutableList<Double> = mutableListOf()
        for(index in firstIndex..lastIndex)
        {
            val breakValue: BigDecimal = step.multiply(BigDecimal.valueOf(index))
            breaks.add(breakValue.toDouble())
        }

        return breaks
    }

    private fun roundUpToNiceStep(roughStep: Double): BigDecimal
    {
        // Round up to the next 1, 2 or 5 times a power of ten

        val exponent: Int = floor(log10(roughStep)).toInt()
        val magnitude: BigDecimal = BigDecimal.ONE.scaleByPowerOfTen(exponent)
        val scaledStep: Double = roughStep / magnitude.toDouble()

        val niceFactor: Int = when
        {
            scaledStep <= 1 -> 1
            scaledStep <= 2 -> 2
            scaledStep <= 5 -> 5
            else -> 10
        }

        return magnitude.multiply(BigDecimal.valueOf(niceFactor.toLong()))
    }
}
