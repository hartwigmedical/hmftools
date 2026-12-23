package com.hartwig.hmftools.common.plot.canvas

import org.jetbrains.letsPlot.commons.geometry.DoubleRectangle
import org.jetbrains.letsPlot.commons.interval.DoubleSpan
import org.jetbrains.letsPlot.letsPlot
import org.junit.Assert.assertEquals
import org.junit.Test

class CanvasPlotTest
{
    @Test
    fun computedPlotBoundsAlignPanelEdgesExceptFreeSides()
    {
        val canvasPlot = CanvasPlot(
            plot = letsPlot(),
            decorations = Decorations(left = 2.0, top = 2.0, right = 2.0, bottom = 2.0),
            freeSides = setOf(Side.LEFT)
        )

        val outerBounds = DoubleRectangle(
            xRange = DoubleSpan(0.0, 100.0),
            yRange = DoubleSpan(0.0, 100.0)
        )

        val panelBounds = DoubleRectangle(
            xRange = DoubleSpan(10.0, 90.0),
            yRange = DoubleSpan(10.0, 90.0)
        )

        val plotBounds: DoubleRectangle = canvasPlot.alignTo(outerBounds, panelBounds).single().bounds

        val actualEdges: List<Double> = listOf(plotBounds.left, plotBounds.top, plotBounds.right, plotBounds.bottom)

        // left is free so extends to the outer bounds; the other sides are the panel bounds plus decorations
        val expectedEdges: List<Double> = listOf(0.0, 8.0, 92.0, 92.0)

        assertEquals(expectedEdges, actualEdges)
    }
}
