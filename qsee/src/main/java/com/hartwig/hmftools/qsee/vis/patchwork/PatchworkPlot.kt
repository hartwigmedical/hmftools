package com.hartwig.hmftools.qsee.vis.patchwork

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

class PatchworkPlot(
    val plot: Plot,
    override val decorations: Decorations,
    override val freeSides: Set<Side>
) : PatchworkCell
{
    fun free(sides: Set<Side>): PatchworkPlot
    {
        return PatchworkPlot(plot, decorations, freeSides + sides)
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

        val plotBounds: DoubleRectangle = DoubleRectangle(
            xRange = DoubleSpan(plotBoundsLeft, plotBoundsRight),
            yRange = DoubleSpan(plotBoundsTop, plotBoundsBottom)
        )

        val alignedPlot: AlignedPlot = AlignedPlot(plot, plotBounds)

        return listOf(alignedPlot)
    }

    companion object
    {
        private const val TRIAL_WIDTH: Double = 1000.0
        private const val TRIAL_HEIGHT: Double = 1000.0

        fun fromPlot(plot: Plot): PatchworkPlot
        {
            return PatchworkPlot(
                plot,
                decorations = calcDecorationSizes(plot),
                freeSides = emptySet()
            )
        }

        private fun calcDecorationSizes(plot: Plot): Decorations
        {
            // Ask lets-plot to render a plot at a sufficiently large size so that nothing clips.
            // Then extract the size of elements bordering the main panel itself.

            val plotBounds: DoubleRectangle = DoubleRectangle(0.0, 0.0, TRIAL_WIDTH, TRIAL_HEIGHT)

            val buildInfo: PlotFigureBuildInfo = buildPlot(plot)
                .withBounds(plotBounds)
                .layoutedByOuterSize()

            val measuredPanelBounds: DoubleRectangle = buildInfo.layoutInfo.geomContentBounds

            val decorations: Decorations = Decorations(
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
