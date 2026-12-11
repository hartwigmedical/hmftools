package com.hartwig.hmftools.qsee.vis.feature

import com.hartwig.hmftools.qsee.feature.FeatureMetadata.FIELD_DISPLAY_NAME
import com.hartwig.hmftools.qsee.feature.FeatureType
import com.hartwig.hmftools.qsee.vis.axis.AxisLabels
import com.hartwig.hmftools.qsee.vis.axis.FeatureValuesRange
import com.hartwig.hmftools.qsee.vis.axis.LogAxis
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
        val yBreaks: List<Double> = LogAxis.breaks(yRange.first, yRange.second)
        val yLabels: List<String> = AxisLabels.absPercent(yBreaks)
        val yLimits: Pair<Double, Double> = LogAxis.expandLimits(yRange.first, yRange.second)

        val plot: Plot = BoxPlot.create(plotData, FIELD_DISPLAY_NAME, yGridLines = yBreaks) +
                scaleYLog10(breaks = yBreaks, labels = yLabels, limits = yLimits) +
                scaleXDiscrete(reverse = true) +
                coordFlip()

        return plot + plotLabels
    }
}
