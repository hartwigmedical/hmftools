package com.hartwig.hmftools.qsee.vis.patchwork

import org.jetbrains.letsPlot.commons.geometry.DoubleRectangle
import org.jetbrains.letsPlot.Figure
import org.jetbrains.letsPlot.commons.interval.DoubleSpan
import org.jetbrains.letsPlot.ggbunch
import org.jetbrains.letsPlot.ggsize
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.themes.theme

class PlotLayout(val pageWidth: Double, val pageHeight: Double)
{
    fun compose(
        plots: List<Figure>,
        ncol: Int,
        widths: List<Double> = List(ncol) { 1.0 },
        heights: List<Double> = List(plots.size / ncol) { 1.0 },
        plotSpacing: Double = PatchworkGrid.DEFAULT_CELL_SPACING
    ): Figure
    {
        require(plots.size % ncol == 0) { "plots size(${plots.size}) must be a multiple of ncol($ncol)" }

        val rootGrid: PatchworkGrid = PatchworkGrid(
            rows = plots.chunked(ncol),
            widths = widths,
            heights = heights,
            cellSpacing = plotSpacing
        )

        val decorations: Decorations = rootGrid.decorations
        val panelWidth: Double = pageWidth - decorations.left - decorations.right
        val panelHeight: Double = pageHeight - decorations.top - decorations.bottom
        require(panelWidth > 0) { "page width($pageWidth) leaves no space for panels after decorations" }
        require(panelHeight > 0) { "page height($pageHeight) leaves no space for panels after decorations" }

        val pageBounds: DoubleRectangle = DoubleRectangle(
            xRange = DoubleSpan(0.0, pageWidth),
            yRange = DoubleSpan(0.0, pageHeight)
        )

        val rootPanelBounds: DoubleRectangle = DoubleRectangle(
            xRange = DoubleSpan(decorations.left, pageWidth - decorations.right),
            yRange = DoubleSpan(decorations.top, pageHeight - decorations.bottom)
        )

        val alignedPlots: List<AlignedPlot> = rootGrid.alignTo(pageBounds, rootPanelBounds)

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

        val page: Figure = ggbunch(bunchPlots, bunchRegions) +
                ggsize(pageWidth, pageHeight) +
                // No page margin or inset, otherwise ggbunch shrinks the regions and the panels no longer align
                theme(plotMargin = 0, plotInset = 0)

        return page
    }
}
