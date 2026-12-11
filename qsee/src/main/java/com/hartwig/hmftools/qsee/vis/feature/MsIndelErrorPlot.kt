package com.hartwig.hmftools.qsee.vis.feature

import com.hartwig.hmftools.common.redux.JitterModelParams.MIN_REPEAT_COUNT
import com.hartwig.hmftools.qsee.feature.FeatureType
import com.hartwig.hmftools.qsee.feature.category.MsIndelErrorPrep.FIELD_CONSENSUS_TYPE
import com.hartwig.hmftools.qsee.feature.category.MsIndelErrorPrep.FIELD_REF_NUM_UNITS
import com.hartwig.hmftools.qsee.feature.category.MsIndelErrorPrep.FIELD_REPEAT_TYPE
import com.hartwig.hmftools.qsee.feature.category.MsIndelErrorPrep.MAX_REF_UNIT_COUNT
import com.hartwig.hmftools.qsee.vis.axis.AxisLabels
import com.hartwig.hmftools.qsee.vis.axis.FeatureValuesRange
import com.hartwig.hmftools.qsee.vis.axis.LinearAxis
import com.hartwig.hmftools.qsee.vis.core.MissingDataPlot
import com.hartwig.hmftools.qsee.vis.core.PointRangePlot
import com.hartwig.hmftools.qsee.vis.data.getPlotDataFor
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.kotlinx.dataframe.api.convert
import org.jetbrains.kotlinx.dataframe.api.toDouble
import org.jetbrains.letsPlot.facet.facetGrid
import org.jetbrains.letsPlot.geom.geomText
import org.jetbrains.letsPlot.intern.Feature
import org.jetbrains.letsPlot.intern.FeatureList
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.label.labs
import org.jetbrains.letsPlot.scale.scaleXContinuous
import org.jetbrains.letsPlot.scale.scaleYContinuous
import org.jetbrains.letsPlot.themes.theme
import kotlin.math.max
import kotlin.math.min

object MsIndelErrorPlot
{
    private val EXTRA_REQUIRED_COLUMNS: List<String> = listOf(FIELD_REF_NUM_UNITS, FIELD_REPEAT_TYPE, FIELD_CONSENSUS_TYPE)

    private val REPEAT_UNIT_LIMITS: Pair<Double, Double> = MIN_REPEAT_COUNT.toDouble() to MAX_REF_UNIT_COUNT.toDouble()

    private val REPEAT_UNIT_BREAKS: List<Double> = (MIN_REPEAT_COUNT..MAX_REF_UNIT_COUNT)
            .filter { it % 3 == 0 }
            .map { it.toDouble() }

    object Rates : FeaturePlot
    {
        override fun create(visData: AnyFrame): Plot
        {
            val plotLabels: FeatureList = labs(title = "Microsatellite indel errors", subtitle = "Rates", x = "Repeat units", y = "Phred score")

            val plotData: AnyFrame = visData.getPlotDataFor(FeatureType.MS_INDEL_ERROR_RATES)
            if(plotData.rowsCount() == 0)
                return MissingDataPlot.create(plotLabels)

            validateColumns(plotData, EXTRA_REQUIRED_COLUMNS)

            val numericData: AnyFrame = plotData.convert(FIELD_REF_NUM_UNITS).toDouble()
            val yMax: Double = FeatureValuesRange.fromPlotData(numericData).second
            val yBreaks: List<Double> = LinearAxis.breaks(0.0, yMax)

            val plot: Plot = PointRangePlot.create(numericData, FIELD_REF_NUM_UNITS, xGridLines = REPEAT_UNIT_BREAKS, yGridLines = yBreaks) +
                    facets() +
                    scaleXContinuous(breaks = REPEAT_UNIT_BREAKS, limits = REPEAT_UNIT_LIMITS) +
                    scaleYContinuous(breaks = yBreaks, limits = 0.0 to yMax)

            return plot + plotLabels
        }
    }

    object Bias : FeaturePlot
    {
        private const val Y_EXPANSION: Double = 0.12
        private const val DIRECTION_TEXT_SIZE: Int = 5
        private const val DIRECTION_TEXT_COLOR: String = "#666666"
        private const val DIRECTION_TEXT_INSET: Double = 0.02

        override fun create(visData: AnyFrame): Plot
        {
            val plotLabels: FeatureList = labs(subtitle = "Bias", x = "Repeat units", y = "Phred score diff.")

            val plotData: AnyFrame = visData.getPlotDataFor(FeatureType.MS_INDEL_ERROR_BIAS)
            if(plotData.rowsCount() == 0)
                return MissingDataPlot.create(plotLabels)

            validateColumns(plotData, EXTRA_REQUIRED_COLUMNS)

            val numericData: AnyFrame = plotData.convert(FIELD_REF_NUM_UNITS).toDouble()
            val yRange: Pair<Double, Double> = FeatureValuesRange.fromPlotData(numericData)
            val yMin: Double = min(yRange.first, 0.0)
            val yMax: Double = max(yRange.second, 0.0)
            val yBreaks: List<Double> = LinearAxis.breaks(yMin, yMax)
            val yLabels: List<String> = AxisLabels.signed(yBreaks)

            val yPadding: Double = Y_EXPANSION * (yMax - yMin)
            val yLimits: Pair<Double, Double> = Pair(yMin - yPadding, yMax + yPadding)

            val plot: Plot = PointRangePlot.create(numericData, FIELD_REF_NUM_UNITS, xGridLines = REPEAT_UNIT_BREAKS, yGridLines = listOf(0.0)) +
                    directionLabels(numericData, yLimits) +
                    facets() +
                    scaleXContinuous(breaks = REPEAT_UNIT_BREAKS, limits = REPEAT_UNIT_LIMITS) +
                    scaleYContinuous(breaks = yBreaks, labels = yLabels, limits = yLimits, expand = listOf(0, 0))

            return plot + plotLabels
        }

        private fun directionLabels(plotData: AnyFrame, yLimits: Pair<Double, Double>): geomText
        {
            // Only in the first panel column
            val firstRepeatUnitType: Any? = plotData[FIELD_REPEAT_TYPE].values().first()

            val yInset: Double = DIRECTION_TEXT_INSET * (yLimits.second - yLimits.first)

            val COL_X = "x"
            val COL_Y = "y"
            val COL_VJUST = "vjust"
            val COL_LABEL = "label"

            val labelData: Map<String, List<Any?>> = mapOf(
                FIELD_REPEAT_TYPE to listOf(firstRepeatUnitType, firstRepeatUnitType),
                COL_X to listOf(REPEAT_UNIT_LIMITS.first, REPEAT_UNIT_LIMITS.first),
                COL_Y to listOf(yLimits.second - yInset, yLimits.first + yInset),
                COL_VJUST to listOf(1, 0),
                COL_LABEL to listOf("More ins errors", "More del errors"),
            )

            val labels: geomText = geomText(
                data = labelData,
                inheritAes = false,
                hjust = 0,
                size = DIRECTION_TEXT_SIZE,
                color = DIRECTION_TEXT_COLOR
            ) {
                x = COL_X
                y = COL_Y
                vjust = COL_VJUST
                label = COL_LABEL
            }

            return labels
        }
    }

    private fun facets(): Feature
    {
        return facetGrid(
            x = FIELD_REPEAT_TYPE,
            y = FIELD_CONSENSUS_TYPE,
            xOrder = 0,
            yOrder = 0
        ) + theme(panelSpacingX = 0)
    }
}
