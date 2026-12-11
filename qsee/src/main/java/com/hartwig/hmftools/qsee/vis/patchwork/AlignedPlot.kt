package com.hartwig.hmftools.qsee.vis.patchwork

import org.jetbrains.letsPlot.commons.geometry.DoubleRectangle
import org.jetbrains.letsPlot.intern.Plot

data class AlignedPlot(val plot: Plot, val bounds: DoubleRectangle)
