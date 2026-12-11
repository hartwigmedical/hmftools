package com.hartwig.hmftools.qsee.vis.patchwork

import org.jetbrains.letsPlot.Figure
import org.jetbrains.letsPlot.commons.geometry.DoubleRectangle
import org.jetbrains.letsPlot.intern.Plot

sealed interface PatchworkCell : Figure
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

    override fun show()
    {
        throw UnsupportedOperationException("compose with PlotLayout first")
    }

    companion object
    {
        fun fromFigure(figure: Figure): PatchworkCell
        {
            val patchworkCell: PatchworkCell = when(figure)
            {
                is PatchworkCell -> figure
                is Plot -> PatchworkPlot.fromPlot(figure)
                else -> throw IllegalArgumentException("unsupported figure(${figure::class.simpleName}), expected a lets-plot Plot or a PatchworkCell")
            }
            return patchworkCell
        }
    }
}
