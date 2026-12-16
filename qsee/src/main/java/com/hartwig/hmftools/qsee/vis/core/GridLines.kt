package com.hartwig.hmftools.qsee.vis.core

import com.hartwig.hmftools.qsee.vis.PlotConstants.COLOR_GRID_LINE
import com.hartwig.hmftools.qsee.vis.PlotConstants.GRID_LINE_SIZE
import org.jetbrains.letsPlot.geom.geomHLine
import org.jetbrains.letsPlot.geom.geomVLine
import org.jetbrains.letsPlot.intern.Feature

object GridLines
{
    private const val COL_GRID_LINE: String = "GridLine"

    fun vertical(xIntercepts: List<Double>): Feature
    {
        return geomVLine(
            data = mapOf(COL_GRID_LINE to xIntercepts),
            color = COLOR_GRID_LINE,
            size = GRID_LINE_SIZE,
            inheritAes = false
        ) {
            xintercept = COL_GRID_LINE
        }
    }

    fun horizontal(yIntercepts: List<Double>): Feature
    {
        return geomHLine(
            data = mapOf(COL_GRID_LINE to yIntercepts),
            color = COLOR_GRID_LINE,
            size = GRID_LINE_SIZE,
            inheritAes = false
        ) {
            yintercept = COL_GRID_LINE
        }
    }
}
