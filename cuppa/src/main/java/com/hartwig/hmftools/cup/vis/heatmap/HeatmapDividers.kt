package com.hartwig.hmftools.cup.vis.heatmap

import org.jetbrains.letsPlot.geom.geomHLine
import org.jetbrains.letsPlot.geom.geomVLine
import org.jetbrains.letsPlot.intern.Feature
import org.jetbrains.letsPlot.intern.FeatureList

object HeatmapDividers
{
    private const val COL_INTERCEPT: String = "intercept"
    private val NO_LINES: Feature = FeatureList(emptyList())

    fun vertical(categoryPositions: Map<String, Double>, toGroup: (String) -> String): Feature
    {
        val dividerPositions: List<Double> = positions(categoryPositions, toGroup).ifEmpty { return NO_LINES }
        val lineData: Map<String, List<Double>> = mapOf(COL_INTERCEPT to dividerPositions)
        return geomVLine(data = lineData, color = Heatmap.COLOR_GROUP_LINE, size = Heatmap.GROUP_LINE_SIZE) { xintercept = COL_INTERCEPT }
    }

    fun horizontal(categoryPositions: Map<String, Double>, toGroup: (String) -> String): Feature
    {
        val dividerPositions: List<Double> = positions(categoryPositions, toGroup).ifEmpty { return NO_LINES }
        val lineData: Map<String, List<Double>> = mapOf(COL_INTERCEPT to dividerPositions)
        return geomHLine(data = lineData, color = Heatmap.COLOR_GROUP_LINE, size = Heatmap.GROUP_LINE_SIZE) { yintercept = COL_INTERCEPT }
    }

    fun positions(categoryPositions: Map<String, Double>, toGroup: (String) -> String): List<Double>
    {
        val categories: List<String> = categoryPositions.keys.toList()

        val dividers: MutableList<Double> = mutableListOf()

        for(index in 1 until categories.size)
        {
            val previousCategory: String = categories[index - 1]
            val currentCategory: String = categories[index]

            val isNewGroup: Boolean = toGroup(currentCategory) != toGroup(previousCategory)

            if(isNewGroup)
            {
                val previousPosition: Double = categoryPositions.getValue(previousCategory)
                val currentPosition: Double = categoryPositions.getValue(currentCategory)
                val divider: Double = (previousPosition + currentPosition) / 2
                dividers.add(divider)
            }
        }

        return dividers
    }
}
