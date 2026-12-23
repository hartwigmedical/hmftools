package com.hartwig.hmftools.common.plot.canvas

import org.jetbrains.letsPlot.commons.geometry.DoubleRectangle
import org.jetbrains.letsPlot.commons.interval.DoubleSpan
import org.jetbrains.letsPlot.ggbunch
import org.jetbrains.letsPlot.ggsize
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.intern.figure.SubPlotsFigure
import org.jetbrains.letsPlot.themes.theme

class CanvasPage(
    val rootCell: CanvasCell,
    val pageWidth: Double,
    val pageHeight: Double,
    val margin: Double = 0.0
)
{
    companion object
    {
        private const val MAX_LAYOUT_ITERATIONS: Int = 5
    }

    fun arrange(): SubPlotsFigure
    {
        val alignedPlots: List<AlignedPlot> = align()

        val page: SubPlotsFigure = toBunch(alignedPlots)
        return page
    }

    internal fun align(): List<AlignedPlot>
    {
        val layoutCell: CanvasCell = CanvasCell.fromFigure(rootCell)

        // lets-plot adapts axis breaks (number of) and labels (angle) to the rendered size.
        // Re-measure each plot at its aligned size until decorations settle.

        var alignedPlots: List<AlignedPlot> = alignLayoutCell(layoutCell)
        for(i in 1 until MAX_LAYOUT_ITERATIONS)
        {
            val decorationsChanged: Boolean = updateDecorations(alignedPlots)

            if(!decorationsChanged)
                break

            alignedPlots = alignLayoutCell(layoutCell)
        }

        return alignedPlots
    }

    private fun alignLayoutCell(layoutCell: CanvasCell): List<AlignedPlot>
    {
        val decorations: Decorations = layoutCell.decorations
        val panelWidth: Double = pageWidth - 2 * margin - decorations.left - decorations.right
        val panelHeight: Double = pageHeight - 2 * margin - decorations.top - decorations.bottom
        require(panelWidth > 0) { "page width($pageWidth) leaves no space for panels after decorations" }
        require(panelHeight > 0) { "page height($pageHeight) leaves no space for panels after decorations" }

        val layoutOuterBounds = DoubleRectangle(
            xRange = DoubleSpan(margin, pageWidth - margin),
            yRange = DoubleSpan(margin, pageHeight - margin)
        )

        val layoutPanelBounds = DoubleRectangle(
            xRange = DoubleSpan(margin + decorations.left, pageWidth - margin - decorations.right),
            yRange = DoubleSpan(margin + decorations.top, pageHeight - margin - decorations.bottom)
        )

        val alignedPlots: List<AlignedPlot> = layoutCell.alignTo(layoutOuterBounds, layoutPanelBounds)
        return alignedPlots
    }

    private fun updateDecorations(alignedPlots: List<AlignedPlot>): Boolean
    {
        var changed: Boolean = false

        for(alignedPlot in alignedPlots)
        {
            val canvasPlot: CanvasPlot = alignedPlot.canvasPlot ?: continue

            val sizedBounds = DoubleRectangle(0.0, 0.0, alignedPlot.bounds.width, alignedPlot.bounds.height)
            val measuredDecorations: Decorations = CanvasPlot.calcDecorationSizes(canvasPlot.plot, sizedBounds)

            if(measuredDecorations != canvasPlot.decorations)
            {
                canvasPlot.decorations = measuredDecorations
                changed = true
            }
        }
        return changed
    }

    private fun toBunch(alignedPlots: List<AlignedPlot>): SubPlotsFigure
    {
        // ggbunch places each plot in a region [x, y, width, height], given as fractions of the page
        val bunchPlots: List<Plot> = alignedPlots.map { alignedPlot -> alignedPlot.plot }
        val bunchRegions: List<List<Double>> = alignedPlots.map { alignedPlot ->
            listOf(
                alignedPlot.bounds.left / pageWidth,
                alignedPlot.bounds.top / pageHeight,
                alignedPlot.bounds.width / pageWidth,
                alignedPlot.bounds.height / pageHeight
            )
        }

        val page: SubPlotsFigure = ggbunch(bunchPlots, bunchRegions) +
                ggsize(pageWidth, pageHeight) +
                // No page margin or inset, otherwise ggbunch shrinks the regions and the panels no longer align
                theme(plotMargin = 0, plotInset = 0)
        return page
    }
}
