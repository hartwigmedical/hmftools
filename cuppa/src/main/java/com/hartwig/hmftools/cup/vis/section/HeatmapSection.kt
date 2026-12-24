package com.hartwig.hmftools.cup.vis.section

import com.hartwig.hmftools.common.plot.canvas.CanvasCell
import org.jetbrains.letsPlot.intern.Plot

data class HeatmapSection(
    val heatmap: CanvasCell,
    val leftAnnotation: Plot,
    val topAnnotation: CanvasCell? = null,
    val rowCount: Int
)
