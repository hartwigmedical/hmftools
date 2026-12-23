package com.hartwig.hmftools.common.plot.canvas

import org.jetbrains.letsPlot.commons.geometry.DoubleRectangle
import org.jetbrains.letsPlot.intern.Plot

data class AlignedPlot(val plot: Plot, val bounds: DoubleRectangle, val canvasPlot: CanvasPlot? = null)
