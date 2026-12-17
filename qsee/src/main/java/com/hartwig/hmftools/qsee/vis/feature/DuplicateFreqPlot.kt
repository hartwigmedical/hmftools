package com.hartwig.hmftools.qsee.vis.feature

import com.hartwig.hmftools.qsee.feature.FeatureType
import com.hartwig.hmftools.qsee.feature.category.DuplicateFreqPrep.FIELD_READ_COUNT
import com.hartwig.hmftools.common.plot.axis.LogAxis
import com.hartwig.hmftools.qsee.vis.core.DistributionPlot
import com.hartwig.hmftools.qsee.vis.core.MissingDataPlot
import com.hartwig.hmftools.qsee.vis.data.getPlotDataFor
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.kotlinx.dataframe.api.convert
import org.jetbrains.kotlinx.dataframe.api.toDouble
import org.jetbrains.letsPlot.intern.FeatureList
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.label.labs
import org.jetbrains.letsPlot.scale.scaleXLog10
import org.jetbrains.letsPlot.scale.scaleYContinuous

object DuplicateFreqPlot : FeaturePlot
{
    override fun create(visData: AnyFrame): Plot
    {
        val plotLabels: FeatureList = labs(title = "Duplicate frequency", x = "Duplicate read count", y = "Read groups")

        val plotData: AnyFrame = visData.getPlotDataFor(FeatureType.DUPLICATE_FREQ)
        if(plotData.rowsCount() == 0)
            return MissingDataPlot.create(plotLabels)

        validateColumns(plotData, listOf(FIELD_READ_COUNT))

        val numericData: AnyFrame = plotData.convert(FIELD_READ_COUNT).toDouble()
        val readCounts: List<Double> = numericData[FIELD_READ_COUNT].values().map { it as Double }
        val xAxis = LogAxis(readCounts.min(), readCounts.max())

        val plot: Plot = DistributionPlot.create(numericData, FIELD_READ_COUNT, xGridLines = xAxis.breaks) +
                scaleXLog10(breaks = xAxis.breaks, format = "d", limits = xAxis.limits, expand = xAxis.expand) +
                scaleYContinuous(format = "~%")

        return plot + plotLabels
    }
}
