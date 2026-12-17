package com.hartwig.hmftools.qsee.vis.feature

import com.hartwig.hmftools.qsee.feature.FeatureMetadata.FIELD_DISPLAY_NAME
import com.hartwig.hmftools.qsee.feature.FeatureType
import com.hartwig.hmftools.common.plot.axis.AxisLabels
import com.hartwig.hmftools.qsee.vis.core.FeatureValuesRange
import com.hartwig.hmftools.common.plot.axis.LogAxis
import com.hartwig.hmftools.qsee.vis.core.BoxPlot
import com.hartwig.hmftools.qsee.vis.core.MissingDataPlot
import com.hartwig.hmftools.qsee.vis.data.getPlotDataFor
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.letsPlot.coord.coordFlip
import org.jetbrains.letsPlot.intern.FeatureList
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.label.labs
import org.jetbrains.letsPlot.scale.scaleXDiscrete
import org.jetbrains.letsPlot.scale.scaleYLog10

object DiscordantFragFreqPlot : FeaturePlot
{
    override fun create(visData: AnyFrame): Plot
    {
        val plotLabels: FeatureList = labs(title = "Discordant fragment frequency", x = "Discordant fragment type", y = "Reads")

        val plotData: AnyFrame = visData.getPlotDataFor(FeatureType.DISCORDANT_FRAG_FREQ)
        if(plotData.rowsCount() == 0)
            return MissingDataPlot.create(plotLabels)

        validateColumns(plotData, listOf(FIELD_DISPLAY_NAME))

        val yRange: Pair<Double, Double> = FeatureValuesRange.fromPlotData(plotData)
        val yAxis = LogAxis(yRange.first, yRange.second)
        val yLabels: List<String> = AxisLabels.absPercent(yAxis.breaks)

        val plot: Plot = BoxPlot.create(plotData, FIELD_DISPLAY_NAME, yGridLines = yAxis.breaks) +
                scaleYLog10(breaks = yAxis.breaks, labels = yLabels, limits = yAxis.limits, expand = yAxis.expand) +
                scaleXDiscrete(reverse = true) +
                coordFlip()

        return plot + plotLabels
    }
}
