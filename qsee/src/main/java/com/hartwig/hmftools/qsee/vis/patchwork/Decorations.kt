package com.hartwig.hmftools.qsee.vis.patchwork

data class Decorations(val left: Double, val top: Double, val right: Double, val bottom: Double)
{
    // A decoration refers to elements bordering the main plot panel, e.g. axis title/text/ticks or facet strips

    fun size(side: Side): Double = when(side)
    {
        Side.LEFT -> left
        Side.TOP -> top
        Side.RIGHT -> right
        Side.BOTTOM -> bottom
    }
}
