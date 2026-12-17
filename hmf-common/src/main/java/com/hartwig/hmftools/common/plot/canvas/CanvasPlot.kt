package com.hartwig.hmftools.common.plot.canvas

import kotlin.math.max
import kotlin.math.min

import org.jetbrains.letsPlot.commons.geometry.DoubleRectangle
import org.jetbrains.letsPlot.commons.interval.DoubleSpan
import org.jetbrains.letsPlot.core.plot.builder.buildinfo.PlotFigureBuildInfo
import org.jetbrains.letsPlot.core.util.MonolithicCommon
import org.jetbrains.letsPlot.core.util.MonolithicCommon.PlotsBuildResult
import org.jetbrains.letsPlot.core.util.sizing.SizingPolicy
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.intern.toSpec

class CanvasPlot internal constructor(
    val plot: Plot,
    override var decorations: Decorations,
    override val freeSides: Set<Side>
) : CanvasCell
{
    fun free(sides: Set<Side>): CanvasPlot
    {
        return CanvasPlot(plot, decorations, freeSides + sides)
    }

    override fun alignTo(outerBounds: DoubleRectangle, panelBounds: DoubleRectangle): List<AlignedPlot>
    {
        /*
        Example: Calculating the left plot bounds of plot B

        |!LLLL[ panel A ]!|
        |  !LL[ panel B ]!|
        |!LL[   panel C ]!|

        |    : outer bounds
        !    : plot bounds
        [ ]  : panel bounds
        L    : decorations

        The absolute position (in the grid) of the left panel bounds `[` for this column of plots has been defined upstream.
        We therefore only need to compute the plot bounds `!` for plot B.

        On a free side (e.g. left of plot C), the plot bounds extend to the outer bounds `|`, and the panel fills whatever room is left.
        */

        var plotBoundsLeft: Double = max(outerBounds.left, panelBounds.left - decorations.left)
        var plotBoundsTop: Double = max(outerBounds.top, panelBounds.top - decorations.top)
        var plotBoundsRight: Double = min(outerBounds.right, panelBounds.right + decorations.right)
        var plotBoundsBottom: Double = min(outerBounds.bottom, panelBounds.bottom + decorations.bottom)

        if(Side.LEFT in freeSides) plotBoundsLeft = outerBounds.left
        if(Side.TOP in freeSides) plotBoundsTop = outerBounds.top
        if(Side.RIGHT in freeSides) plotBoundsRight = outerBounds.right
        if(Side.BOTTOM in freeSides) plotBoundsBottom = outerBounds.bottom

        val plotBounds = DoubleRectangle(
            xRange = DoubleSpan(plotBoundsLeft, plotBoundsRight),
            yRange = DoubleSpan(plotBoundsTop, plotBoundsBottom)
        )

        requireMinPanelSize(plotBounds)

        val alignedPlot = AlignedPlot(plot, plotBounds, this)

        return listOf(alignedPlot)
    }

    private fun requireMinPanelSize(plotBounds: DoubleRectangle)
    {
        // lets-plot never shrinks a panel below its minimum size. Decorations then overflow the plot bounds and are clipped

        val panelWidth: Double = plotBounds.width - decorations.left - decorations.right
        val panelHeight: Double = plotBounds.height - decorations.top - decorations.bottom

        require(panelWidth >= MIN_PANEL_SIZE && panelHeight >= MIN_PANEL_SIZE)
        {
            String.format(
                "panel size(%.1f x %.1f) is below the lets-plot minimum(%.0f x %.0f), increase the page size",
                panelWidth, panelHeight, MIN_PANEL_SIZE, MIN_PANEL_SIZE
            )
        }
    }

    companion object
    {
        private val TRIAL_BOUNDS: DoubleRectangle = DoubleRectangle(0.0, 0.0, 1000.0, 1000.0)

        private const val MIN_PANEL_SIZE: Double = 50.0  // Matches internal constant of lets-plot

        fun fromPlot(plot: Plot): CanvasPlot
        {
            return CanvasPlot(
                plot,
                decorations = calcDecorationSizes(plot),
                freeSides = emptySet()
            )
        }

        internal fun calcDecorationSizes(plot: Plot, plotBounds: DoubleRectangle = TRIAL_BOUNDS): Decorations
        {
            // Ask lets-plot to render a plot at a sufficiently large size so that nothing clips.
            // Then extract the size of elements bordering the main panel itself.

            val buildInfo: PlotFigureBuildInfo = buildPlot(plot)
                .withBounds(plotBounds)
                .layoutedByOuterSize()

            val measuredPanelBounds: DoubleRectangle = buildInfo.layoutInfo.geomContentBounds

            val decorations = Decorations(
                left = measuredPanelBounds.left,
                top = measuredPanelBounds.top,
                right = plotBounds.right - measuredPanelBounds.right,
                bottom = plotBounds.bottom - measuredPanelBounds.bottom
            )
            return decorations
        }

        private fun buildPlot(plot: Plot): PlotFigureBuildInfo
        {
            val buildResult: PlotsBuildResult = MonolithicCommon.buildPlotsFromProcessedSpecs(
                plotSpec = MonolithicCommon.processRawSpecs(plot.toSpec()),
                containerSize = null,
                sizingPolicy = SizingPolicy.keepFigureDefaultSize()
            )

            if(buildResult is PlotsBuildResult.Error)
                throw IllegalStateException("Failed to build plot: ${buildResult.error}")

            val successResult: PlotsBuildResult.Success = buildResult as PlotsBuildResult.Success
            val buildInfo: PlotFigureBuildInfo = successResult.buildInfo as PlotFigureBuildInfo

            return buildInfo
        }
    }
}
