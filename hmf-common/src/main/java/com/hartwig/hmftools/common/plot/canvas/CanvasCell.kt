package com.hartwig.hmftools.common.plot.canvas

import org.jetbrains.letsPlot.Figure
import org.jetbrains.letsPlot.commons.geometry.DoubleRectangle
import org.jetbrains.letsPlot.intern.Plot

sealed interface CanvasCell : Figure
{
    val decorations: Decorations
    val freeSides: Set<Side>

    /*

    |  LLL[  panel A  ]RRR|
    |    L[  panel B    ]R|

    |    : outer bounds, the space given to the cell
    [ ]  : panel bounds, aligned with cells in the same column/row, unless freed (e.g. right side of panel B)
    L, R : decorations (e.g. axis, title)

    */
    fun alignTo(outerBounds: DoubleRectangle, panelBounds: DoubleRectangle): List<AlignedPlot>

    fun annotate(
        side: Side,
        text: String,
        textTheme: Map<String, Any>? = null,
        alignToPanel: Boolean = false
    ): CanvasCell
    {
        return SideAnnotatedCell.create(this, side, text, textTheme, alignToPanel)
    }

    override fun show()
    {
        throw UnsupportedOperationException("arrange with CanvasPage first")
    }

    companion object
    {
        fun fromFigure(figure: Figure): CanvasCell
        {
            val canvasCell: CanvasCell = when(figure)
            {
                // Objects are copied so that each placement re-measures its own decorations

                is CanvasPlot -> CanvasPlot(figure.plot, figure.decorations, figure.freeSides)
                is CanvasGrid -> CanvasGrid(figure.plotRows, figure.widths, figure.heights, figure.cellSpacing)
                is SideAnnotatedCell -> figure.copy()
                is Plot -> CanvasPlot.fromPlot(figure)
                else -> throw IllegalArgumentException("unsupported figure(${figure::class.simpleName}), expected a lets-plot Plot or a CanvasCell")
            }
            return canvasCell
        }
    }
}
