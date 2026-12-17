package com.hartwig.hmftools.qsee.vis.core

import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_VALUE
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_SAMPLE_TYPE
import com.hartwig.hmftools.qsee.common.SampleType
import com.hartwig.hmftools.qsee.vis.PlotConstants.BASE_THEME
import com.hartwig.hmftools.qsee.vis.PlotConstants.COHORT_ALPHA
import com.hartwig.hmftools.qsee.vis.PlotConstants.NO_COMPONENT
import com.hartwig.hmftools.qsee.vis.PlotConstants.SAMPLE_TYPE_COLORS
import com.hartwig.hmftools.common.plot.axis.AxisLabels
import com.hartwig.hmftools.common.plot.axis.LinearAxis
import com.hartwig.hmftools.qsee.vis.data.NamedPercentile
import com.hartwig.hmftools.qsee.vis.data.hasCohortData
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.kotlinx.dataframe.AnyRow
import org.jetbrains.kotlinx.dataframe.api.concat
import org.jetbrains.kotlinx.dataframe.api.convert
import org.jetbrains.kotlinx.dataframe.api.getValue
import org.jetbrains.kotlinx.dataframe.api.groupBy
import org.jetbrains.kotlinx.dataframe.api.maxBy
import org.jetbrains.kotlinx.dataframe.api.toDouble
import org.jetbrains.kotlinx.dataframe.api.toMap
import org.jetbrains.kotlinx.dataframe.api.update
import org.jetbrains.kotlinx.dataframe.api.where
import org.jetbrains.kotlinx.dataframe.api.with
import org.jetbrains.letsPlot.geom.geomLine
import org.jetbrains.letsPlot.geom.geomRibbon
import org.jetbrains.letsPlot.geom.geomSegment
import org.jetbrains.letsPlot.intern.Feature
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.letsPlot
import org.jetbrains.letsPlot.scale.scaleColorManual
import org.jetbrains.letsPlot.scale.scaleFillManual
import org.jetbrains.letsPlot.scale.scaleXContinuous
import org.jetbrains.letsPlot.scale.scaleYContinuous
import kotlin.math.abs
import kotlin.math.ceil
import kotlin.math.floor

object DistributionPlot
{
    private const val PEAK_SEARCH_START_FRACTION: Double = 0.05
    private const val PEAK_SEARCH_END_FRACTION: Double = 0.95
    private const val LINE_SIZE: Double = 1.5

    fun create(
        plotData: AnyFrame,
        xColumn: String,
        xGridLines: List<Double> = emptyList(),
        yGridLines: List<Double> = emptyList(),
        showPeaks: Boolean = false,
        mirrored: Boolean = false,
    ): Plot
    {
        var plotDataModified: AnyFrame
        plotDataModified = plotData.convert(xColumn).toDouble()
        plotDataModified = if(mirrored) invertNormalValues(plotDataModified) else plotDataModified

        val xValues: List<Double> = plotDataModified[xColumn].values().filterIsInstance<Double>()
        val xBreaks: List<Double> = LinearAxis(xValues.min(), xValues.max()).breaks

        val yRange: Pair<Double, Double> = FeatureValuesRange.fromPlotData(plotDataModified)
        val yBreaks: List<Double> = LinearAxis(yRange.first, yRange.second).breaks

        val yLabels: List<String>? = if(mirrored) AxisLabels.absPercent(yBreaks) else null

        var plot: Plot = letsPlot(plotDataModified.toMap()) { x = xColumn; y = COL_FEATURE_VALUE; group = COL_SAMPLE_TYPE }

        plot += if(xGridLines.isNotEmpty()) GridLines.vertical(xGridLines) else NO_COMPONENT
        plot += if(yGridLines.isNotEmpty()) GridLines.horizontal(yGridLines) else NO_COMPONENT
        plot += if(mirrored) GridLines.horizontal(listOf(0.0)) else NO_COMPONENT

        plot += if(plotData.hasCohortData()) cohortRibbons() else NO_COMPONENT
        plot += geomLine(size = LINE_SIZE) { color = COL_SAMPLE_TYPE }

        plot += if(showPeaks) samplePeakSegments(plotDataModified, xColumn) else NO_COMPONENT
        plot += scaleColorManual(values = SAMPLE_TYPE_COLORS)
        plot += scaleXContinuous(breaks = xBreaks)
        plot += scaleYContinuous(breaks = yBreaks, labels = yLabels)

        return plot + BASE_THEME
    }

    private fun cohortRibbons(): Feature
    {
        return geomRibbon(alpha = COHORT_ALPHA * 0.5, linetype = "blank") {
            ymin = NamedPercentile.MIN.columnName
            ymax = NamedPercentile.MAX.columnName
            fill = COL_SAMPLE_TYPE
        } + scaleFillManual(values = SAMPLE_TYPE_COLORS)
    }

    private fun invertNormalValues(data: AnyFrame): AnyFrame
    {
        val sampleTypeCount: Int = data[COL_SAMPLE_TYPE].countDistinct()
        if(sampleTypeCount < 2)
            return data

        val valueColumnNames: List<String> = listOf(COL_FEATURE_VALUE) + NamedPercentile.entries.map { it.columnName }
        val valueColumnNameArray: Array<String> = valueColumnNames.toTypedArray()

        val invertedData: AnyFrame = data
            .update(*valueColumnNameArray)
            .where {
                val sampleType: SampleType = getValue(COL_SAMPLE_TYPE)
                sampleType == SampleType.NORMAL
            }
            .with { value ->
                val numericValue: Double? = value as Double?
                if(numericValue == null) null else -numericValue
            }

        return invertedData
    }

    private fun samplePeakSegments(data: AnyFrame, xColumn: String): geomSegment
    {
        val maxRows: MutableList<AnyRow> = mutableListOf()

        for(sampleData in data.groupBy(COL_SAMPLE_TYPE).groups.values())
        {
            val rowCount: Int = sampleData.rowsCount()
            val searchStart: Int = floor(rowCount * PEAK_SEARCH_START_FRACTION).toInt()
            val searchEnd: Int = ceil(rowCount * PEAK_SEARCH_END_FRACTION).toInt()
            val searchData: AnyFrame = sampleData[searchStart until searchEnd]

            val maxRow: AnyRow = searchData.maxBy { row ->
                val featureValue: Double = row.getValue(COL_FEATURE_VALUE)
                abs(featureValue)
            }
            maxRows.add(maxRow)
        }

        val peakData: AnyFrame = maxRows.concat()

        val peakSegments = geomSegment(data = peakData.toMap(), y = 0.0, size = 0.4) {
            x = xColumn
            xend = xColumn
            yend = COL_FEATURE_VALUE
            color = COL_SAMPLE_TYPE
        }

        return peakSegments
    }
}
