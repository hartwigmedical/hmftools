package com.hartwig.hmftools.qsee.vis.core

import com.hartwig.hmftools.qsee.common.QseeConstants.QC_LOGGER
import com.hartwig.hmftools.qsee.vis.core.PlotConstants.BASE_THEME
import org.jetbrains.letsPlot.geom.geomText
import org.jetbrains.letsPlot.intern.FeatureList
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.letsPlot
import org.jetbrains.letsPlot.themes.elementBlank
import org.jetbrains.letsPlot.themes.theme

object MissingDataPlot
{
    fun create(plotLabels: FeatureList): Plot
    {
        QC_LOGGER.warn("Missing sample data - creating empty plot")

        val plot: Plot = letsPlot() +
                geomText(x = 0, y = 0, label = "Missing sample data") +
                plotLabels +
                BASE_THEME +
                theme(axisText = elementBlank(), axisTicks = elementBlank())

        return plot
    }
}
