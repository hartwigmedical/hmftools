package com.hartwig.hmftools.qsee.vis.feature

import java.math.BigDecimal
import java.math.MathContext
import java.math.RoundingMode

import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_VALUE
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_SAMPLE_TYPE
import com.hartwig.hmftools.qsee.common.SampleType
import com.hartwig.hmftools.qsee.feature.FeatureMetadata.FIELD_DISPLAY_NAME
import com.hartwig.hmftools.qsee.feature.FeatureMetadata.FIELD_FEATURE_GROUP
import com.hartwig.hmftools.qsee.feature.FeatureMetadata.FIELD_NUMBER_FORMAT
import com.hartwig.hmftools.qsee.feature.FeatureMetadata.FIELD_QC_STATUS
import com.hartwig.hmftools.qsee.feature.FeatureType
import com.hartwig.hmftools.qsee.feature.NumberFormat
import com.hartwig.hmftools.qsee.feature.category.table.SummaryTableGroup
import com.hartwig.hmftools.qsee.status.QcStatusType
import com.hartwig.hmftools.qsee.vis.PlotConstants.BASE_THEME
import com.hartwig.hmftools.qsee.vis.PlotConstants.NO_COMPONENT
import com.hartwig.hmftools.qsee.vis.PlotConstants.QC_STATUS_COLORS
import com.hartwig.hmftools.qsee.vis.PlotConstants.SAMPLE_TYPE_COLORS
import com.hartwig.hmftools.qsee.vis.PlotConstants.SAMPLE_TYPE_DISPLAY_NAMES
import com.hartwig.hmftools.qsee.vis.core.FeatureValuesRange
import com.hartwig.hmftools.qsee.vis.core.GridLines
import com.hartwig.hmftools.common.plot.axis.LinearAxis
import com.hartwig.hmftools.common.plot.axis.LogAxis
import com.hartwig.hmftools.qsee.vis.core.BoxPlot
import com.hartwig.hmftools.qsee.vis.core.MissingDataPlot
import com.hartwig.hmftools.qsee.vis.data.NamedPercentile
import com.hartwig.hmftools.qsee.vis.data.getPlotDataFor
import com.hartwig.hmftools.common.plot.canvas.CanvasGrid
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.kotlinx.dataframe.api.add
import org.jetbrains.kotlinx.dataframe.api.filter
import org.jetbrains.kotlinx.dataframe.api.getValue
import org.jetbrains.kotlinx.dataframe.api.sortWith
import org.jetbrains.kotlinx.dataframe.api.toMap
import org.jetbrains.kotlinx.dataframe.api.update
import org.jetbrains.kotlinx.dataframe.api.where
import org.jetbrains.kotlinx.dataframe.api.with
import org.jetbrains.letsPlot.Figure
import org.jetbrains.letsPlot.coord.coordCartesian
import org.jetbrains.letsPlot.coord.coordFlip
import org.jetbrains.letsPlot.geom.geomText
import org.jetbrains.letsPlot.geom.geomTile
import org.jetbrains.letsPlot.intern.Feature
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.label.labs
import org.jetbrains.letsPlot.letsPlot
import org.jetbrains.letsPlot.scale.scaleColorManual
import org.jetbrains.letsPlot.scale.scaleFillManual
import org.jetbrains.letsPlot.scale.scaleXDiscrete
import org.jetbrains.letsPlot.scale.scaleYContinuous
import org.jetbrains.letsPlot.scale.scaleYDiscrete
import org.jetbrains.letsPlot.scale.scaleYLog10
import org.jetbrains.letsPlot.themes.elementBlank
import org.jetbrains.letsPlot.themes.theme

object SummaryTablePlot : FeaturePlot
{
    private const val TITLE: String = "Summary table"

    private const val SUB_TABLE_SPACING: Double = 4.0
    private const val VALUE_TEXT_SIZE: Double = 12.0

    private val COMPARISON_PLOT_MARGIN: List<Double> = listOf(3.0, 30.0, 3.0, 3.0)

    private val SUB_TABLE_SPECS: Map<SummaryTableGroup, List<SubTableSpec>> = mapOf(

        SummaryTableGroup.MAPPING to listOf(
            SubTableSpec(numberFormat = NumberFormat.NUMBER, minUpperLimit = 100.0),
            SubTableSpec(numberFormat = NumberFormat.PERCENT, minUpperLimit = 1.0)
        ),

        SummaryTableGroup.COPY_NUMBER to listOf(
            SubTableSpec(numberFormat = NumberFormat.NUMBER, minUpperLimit = 4.0),
            SubTableSpec(numberFormat = NumberFormat.PERCENT, minUpperLimit = 1.0),
            SubTableSpec(numberFormat = NumberFormat.LOG10, minUpperLimit = 1000.0)
        ),

        SummaryTableGroup.CONTAMINATION to listOf(
            SubTableSpec(numberFormat = NumberFormat.PERCENT, minUpperLimit = 1.0)
        ),

        SummaryTableGroup.TMB to listOf(
            SubTableSpec(numberFormat = NumberFormat.LOG10, minUpperLimit = 1000.0)
        )
    )

    override fun create(visData: AnyFrame): Figure
    {
        val plotData: AnyFrame = visData.getPlotDataFor(FeatureType.SUMMARY_TABLE)
        if(plotData.rowsCount() == 0)
            return MissingDataPlot.create(labs(title = TITLE))

        validateColumns(plotData, listOf(FIELD_FEATURE_GROUP, FIELD_DISPLAY_NAME, FIELD_NUMBER_FORMAT, FIELD_QC_STATUS))

        val subTables: List<SubPlot> = SUB_TABLE_SPECS.flatMap { (featureGroup, specs) ->

            val groupSubTables: List<SubPlot> = specs
                .map { spec -> SubPlot(featureGroup, spec, plotData) }
                .filter { subTable -> subTable.rowCount > 0 }

            groupSubTables.firstOrNull()?.showTitle = true

            groupSubTables
        }

        subTables.lastOrNull()?.showSampleTypeLabel = true

        val rows: List<List<Figure>> = subTables.map { subTable ->
            listOf(
                subTable.valuesPlot(),
                subTable.comparisonPlot()
            )
        }

        val grid = CanvasGrid(
            rows = rows,
            widths = listOf(1.0, 1.0),
            heights = subTables.map { subTable -> subTable.rowCount.toDouble() },
            cellSpacing = SUB_TABLE_SPACING
        )
        return grid
    }

    private data class SubTableSpec(
        val numberFormat: NumberFormat,
        val minUpperLimit: Double
    )

    private class SubPlot(val featureGroup: SummaryTableGroup, val spec: SubTableSpec, plotData: AnyFrame)
    {
        var showTitle: Boolean = false
        var showSampleTypeLabel: Boolean = false

        val presentSampleTypes: List<SampleType> = SampleType.entries.filter { it in plotData[COL_SAMPLE_TYPE].values() }

        private val subPlotData: AnyFrame = plotData.filter { row ->
            row.getValue<String>(FIELD_FEATURE_GROUP) == featureGroup.displayName() &&
            row.getValue<NumberFormat>(FIELD_NUMBER_FORMAT) == spec.numberFormat
        }

        private val valueRange: Pair<Double, Double> = FeatureValuesRange.fromPlotData(subPlotData)

        val rowNames: List<String> = subPlotData[FIELD_DISPLAY_NAME].values().map { it as String }.distinct()
        val rowCount: Int = rowNames.size

        val rowLimits: Pair<Double, Double> = Pair(-0.5, rowCount - 0.5)
        val dividerPositions: List<Double> = (0 until rowCount - 1).map { it + 0.5 }

        fun valuesPlot(): Plot
        {
            val subPlotDataWithLabels: AnyFrame = subPlotData.add(COL_VALUE_LABEL) {
                val value: Double = getValue(COL_FEATURE_VALUE)
                val decimal: BigDecimal = BigDecimal.valueOf(value)
                when
                {
                    spec.numberFormat == NumberFormat.PERCENT ->
                        decimal
                            .multiply(BigDecimal.valueOf(100))
                            .setScale(1, RoundingMode.HALF_UP)
                            .toPlainString() + "%"
                    value < 1 ->
                        decimal
                            .round(MathContext(2))
                            .stripTrailingZeros()
                            .toPlainString()
                    else ->
                        decimal
                            .setScale(1, RoundingMode.HALF_UP)
                            .stripTrailingZeros()
                            .toPlainString()
                }
            }

            val flaggedData: AnyFrame = subPlotData.filter { row ->
                val qcStatusType: QcStatusType = row.getValue(FIELD_QC_STATUS)
                qcStatusType == QcStatusType.FAIL || qcStatusType == QcStatusType.WARN
            }

            var plot: Plot = letsPlot(subPlotDataWithLabels.toMap()) { x = COL_SAMPLE_TYPE; y = FIELD_DISPLAY_NAME }

            plot += if(flaggedData.rowsCount() > 0)
                geomTile(data = flaggedData.toMap()) { fill = FIELD_QC_STATUS }
            else
                NO_COMPONENT

            plot += if(rowCount > 1) GridLines.horizontal(dividerPositions) else NO_COMPONENT

            plot += geomText(size = VALUE_TEXT_SIZE) { label = COL_VALUE_LABEL; color = COL_SAMPLE_TYPE }

            plot += scaleFillManual(values = QC_STATUS_COLORS)
            plot += scaleColorManual(values = SAMPLE_TYPE_COLORS)
            plot += scaleXDiscrete(limits = presentSampleTypes, labels = presentSampleTypes.map { SAMPLE_TYPE_DISPLAY_NAMES[it] })
            plot += scaleYDiscrete(limits = rowNames.reversed())
            plot += coordCartesian(xlim = Pair(-0.5, presentSampleTypes.size - 0.5), ylim = rowLimits)

            plot += BASE_THEME
            plot += labs(title = featureGroup.displayName().takeIf { showTitle })
            plot += theme(axisTitleX = elementBlank(), axisTitleY = elementBlank())
            plot += if(showSampleTypeLabel) NO_COMPONENT else theme(axisTextX = elementBlank(), axisTicksX = elementBlank())

            return plot
        }

        fun comparisonPlot(): Plot
        {
            // Dodge places the first sample type lowest. Therefore, reverse sample type order to put tumor on top
            var subPlotDataModified: AnyFrame = subPlotData.sortWith(compareByDescending { row ->
                row.getValue<SampleType>(COL_SAMPLE_TYPE).ordinal
            })

            val yScale: Feature
            if(spec.numberFormat == NumberFormat.LOG10)
            {
                val axisMin: Double = if(valueRange.first > 0) minOf(1.0, valueRange.first) else 1.0
                val axisMax: Double = maxOf(spec.minUpperLimit, valueRange.second)
                val logAxis = LogAxis(axisMin, axisMax)

                // Zeros cannot be shown on a log axis. Draw them at the axis start
                for(column in NamedPercentile.entries.map { it.columnName } + COL_FEATURE_VALUE)
                {
                    subPlotDataModified = subPlotDataModified
                        .update(column)
                        .where { value -> value == 0.0 }
                        .with { logAxis.limits.first }
                }

                yScale = scaleYLog10(limits = logAxis.limits, breaks = logAxis.breaks, format = "~g", expand = logAxis.expand)
            }
            else
            {
                val axisMin: Double = minOf(0.0, valueRange.first)
                val axisMax: Double = maxOf(spec.minUpperLimit, valueRange.second)
                val linearAxis = LinearAxis(axisMin, axisMax)

                val format: String? = if(spec.numberFormat == NumberFormat.PERCENT) ".0%" else null

                yScale = scaleYContinuous(limits = linearAxis.limits, breaks = linearAxis.breaks, expand = linearAxis.expand, format = format)
            }

            // Dodge splits the box width across sample types. Scale it, so that tumor-only boxes are not wider than others
            val subPlotSampleTypeCount: Int = subPlotData[COL_SAMPLE_TYPE].values().distinct().size
            val boxWidth: Double = BoxPlot.BOX_WIDTH * subPlotSampleTypeCount / presentSampleTypes.size

            var plot: Plot = BoxPlot.create(subPlotDataModified, FIELD_DISPLAY_NAME, boxWidth = boxWidth)

            plot += if(rowCount > 1) GridLines.vertical(dividerPositions) else NO_COMPONENT

            plot += yScale
            plot += scaleXDiscrete(limits = rowNames.reversed())
            plot += coordFlip(xlim = rowLimits)

            // Row names are already shown by the values plot
            plot += theme(
                axisTitleX = elementBlank(),
                axisTitleY = elementBlank(),
                axisTextX = elementBlank(),
                axisTicksX = elementBlank(),
                axisLineX = elementBlank(),
                plotMargin = COMPARISON_PLOT_MARGIN
            )

            return plot
        }

        companion object
        {
            private const val COL_VALUE_LABEL: String = "ValueLabel"
        }
    }
}
