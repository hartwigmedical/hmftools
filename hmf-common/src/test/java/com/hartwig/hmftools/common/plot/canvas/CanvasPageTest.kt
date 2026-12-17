package com.hartwig.hmftools.common.plot.canvas

import org.jetbrains.letsPlot.commons.geometry.DoubleRectangle
import org.jetbrains.letsPlot.geom.geomPoint
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.letsPlot
import org.junit.Assert.assertEquals
import org.junit.Test

class CanvasPageTest
{
    @Test
    fun panelsAlignWhenLetsPlotRemovesOrRotatesCrowdedAxisLabels()
    {
        val fewerYBreaksPlot: Plot = pointPlot(x = listOf(1, 10), y = listOf(0.09, 0.94))

        val categories: List<String> = listOf("category 1", "category 2", "category 3", "category 4", "category 5")
        val rotatedXLabelsPlot: Plot = pointPlot(x = categories, y = List(categories.size) { "a" })

        val fixedPlot: Plot = pointPlot(x = listOf("a"), y = listOf("a"))

        val grid = CanvasGrid(
            rows = listOf(
                listOf(fewerYBreaksPlot, rotatedXLabelsPlot),
                listOf(fixedPlot, fixedPlot)
            )
        )

        val canvasPage = CanvasPage(
            rootCell = grid,
            pageWidth = 600.0,
            pageHeight = 500.0
        )

        val alignedPlots: List<AlignedPlot> = canvasPage.align()

        val topLeftPanelBounds: DoubleRectangle = renderedPanelBounds(alignedPlots[0])
        val topRightPanelBounds: DoubleRectangle = renderedPanelBounds(alignedPlots[1])
        val bottomLeftPanelBounds: DoubleRectangle = renderedPanelBounds(alignedPlots[2])

        assertEquals(topLeftPanelBounds.left, bottomLeftPanelBounds.left, 1e-6)
        assertEquals(topLeftPanelBounds.bottom, topRightPanelBounds.bottom, 1e-6)
    }

    private fun pointPlot(x: List<Any>, y: List<Any>): Plot
    {
        val data: Map<String, List<Any>> = mapOf("x" to x, "y" to y)
        val plot: Plot = letsPlot(data) { this.x = "x"; this.y = "y" } + geomPoint()
        return plot
    }

    private fun renderedPanelBounds(alignedPlot: AlignedPlot): DoubleRectangle
    {
        val plotBounds: DoubleRectangle = alignedPlot.bounds
        val plotSize = DoubleRectangle(0.0, 0.0, plotBounds.width, plotBounds.height)
        val decorations: Decorations = CanvasPlot.calcDecorationSizes(alignedPlot.plot, plotSize)

        val panelBounds = DoubleRectangle(
            plotBounds.left + decorations.left,
            plotBounds.top + decorations.top,
            plotBounds.width - decorations.left - decorations.right,
            plotBounds.height - decorations.top - decorations.bottom
        )
        return panelBounds
    }
}
