package com.hartwig.hmftools.qsee.vis.axis

import org.jetbrains.letsPlot.geom.geomHLine
import org.jetbrains.letsPlot.geom.geomVLine
import org.jetbrains.letsPlot.intern.Feature

object GridLines
{
    private const val COL_GRID_LINE: String = "GridLine"
    private const val COLOR: String = "#E5E5E5"

    fun vertical(xIntercepts: List<Double>): Feature
    {
        return geomVLine(
            data = mapOf(COL_GRID_LINE to xIntercepts),
            color = COLOR,
            inheritAes = false
        ) {
            xintercept = COL_GRID_LINE
        }
    }

    fun horizontal(yIntercepts: List<Double>): Feature
    {
        return geomHLine(
            data = mapOf(COL_GRID_LINE to yIntercepts),
            color = COLOR,
            inheritAes = false
        ) {
            yintercept = COL_GRID_LINE
        }
    }
}
