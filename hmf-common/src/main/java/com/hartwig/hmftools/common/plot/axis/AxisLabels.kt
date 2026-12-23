package com.hartwig.hmftools.common.plot.axis

import java.math.BigDecimal

object AxisLabels
{
    fun signed(breaks: List<Double>): List<String>
    {
        val labels: MutableList<String> = mutableListOf()
        for(breakValue in breaks)
        {
            val number: String = BigDecimal.valueOf(breakValue).stripTrailingZeros().toPlainString()
            labels.add(if(breakValue > 0) "+$number" else number)
        }
        return labels
    }

    fun absPercent(breaks: List<Double>): List<String>
    {
        val labels: MutableList<String> = mutableListOf()
        for(breakValue in breaks)
        {
            val percent: BigDecimal = BigDecimal.valueOf(breakValue).abs().multiply(BigDecimal.valueOf(100))
            labels.add(percent.stripTrailingZeros().toPlainString() + "%")
        }
        return labels
    }
}
