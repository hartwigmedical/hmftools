package com.hartwig.hmftools.qsee.vis.feature

import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_VALUE
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_SAMPLE_TYPE
import com.hartwig.hmftools.qsee.feature.FeatureType
import com.hartwig.hmftools.qsee.feature.category.BaseQualRecalibrationPrep.FIELD_ORIGINAL_QUAL_BIN
import com.hartwig.hmftools.qsee.feature.category.BaseQualRecalibrationPrep.FIELD_READ_ORIENTATION
import com.hartwig.hmftools.qsee.feature.category.BaseQualRecalibrationPrep.FIELD_READ_TYPE
import com.hartwig.hmftools.qsee.feature.category.BaseQualRecalibrationPrep.FIELD_STANDARD_MUTATION
import com.hartwig.hmftools.qsee.feature.category.BaseQualRecalibrationPrep.FIELD_STANDARD_TRINUC_CONTEXT
import com.hartwig.hmftools.qsee.feature.category.bqr.BaseQualBin
import com.hartwig.hmftools.qsee.vis.PlotConstants.BASE_TEXT
import com.hartwig.hmftools.qsee.vis.PlotConstants.READ_ORIENTATION_SHAPES
import com.hartwig.hmftools.qsee.vis.PlotConstants.SAMPLE_TYPE_DISPLAY_NAMES
import com.hartwig.hmftools.qsee.vis.PlotConstants.COLOR_GRID_LINE
import com.hartwig.hmftools.qsee.vis.PlotConstants.GRID_LINE_SIZE
import com.hartwig.hmftools.common.plot.axis.AxisLabels
import com.hartwig.hmftools.qsee.vis.core.FeatureValuesRange
import com.hartwig.hmftools.qsee.vis.core.GridLines
import com.hartwig.hmftools.common.plot.axis.LinearAxis
import com.hartwig.hmftools.qsee.vis.core.BoxPlot
import com.hartwig.hmftools.qsee.vis.core.MissingDataPlot
import com.hartwig.hmftools.qsee.vis.data.NamedPercentile
import com.hartwig.hmftools.qsee.vis.data.getPlotDataFor
import com.hartwig.hmftools.common.plot.canvas.CanvasCell
import com.hartwig.hmftools.common.plot.canvas.CanvasGrid
import com.hartwig.hmftools.common.plot.canvas.Side
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.kotlinx.dataframe.AnyRow
import org.jetbrains.kotlinx.dataframe.api.add
import org.jetbrains.kotlinx.dataframe.api.groupBy
import org.jetbrains.kotlinx.dataframe.api.getValue
import org.jetbrains.kotlinx.dataframe.api.sortWith
import org.jetbrains.kotlinx.dataframe.api.update
import org.jetbrains.kotlinx.dataframe.api.where
import org.jetbrains.kotlinx.dataframe.api.withNull
import org.jetbrains.letsPlot.Figure
import org.jetbrains.letsPlot.facet.facetGrid
import org.jetbrains.letsPlot.geom.geomVLine
import org.jetbrains.letsPlot.intern.Feature
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.label.labs
import org.jetbrains.letsPlot.scale.scaleShapeManual
import org.jetbrains.letsPlot.scale.scaleYContinuous
import org.jetbrains.letsPlot.themes.elementBlank
import org.jetbrains.letsPlot.themes.elementText
import org.jetbrains.letsPlot.themes.theme

object BaseQualRecalibrationPlot
{
    private const val Y_LABEL: String = "Phred score adjustment"

    private val Y_LABEL_TEXT_THEME: Map<String, Any> = BASE_TEXT + elementText(size = 26)

    object ByOriginalBaseQual : FeaturePlot
    {
        private const val TITLE: String = "BQR by original base quality"
        private const val X_LABEL: String = "Sample type"
        private const val ROW_FACET_LABEL: String = "Original base quality"

        override fun create(visData: AnyFrame): Figure
        {
            val plotData: AnyFrame = visData.getPlotDataFor(FeatureType.BQR_PER_ORIG_QUAL)
            if(plotData.rowsCount() == 0)
                return MissingDataPlot.create(labs(title = TITLE, x = X_LABEL, y = Y_LABEL))

            validateColumns(plotData, listOf(
                FIELD_READ_TYPE,
                FIELD_STANDARD_MUTATION,
                FIELD_READ_ORIENTATION,
                FIELD_ORIGINAL_QUAL_BIN
            ))

            val sortedData: AnyFrame = plotData.sortWith(compareBy { row -> qualBinOrder(row) })

            val subplots: Subplots = createSubplots(
                sortedData,
                COL_SAMPLE_TYPE,
                FIELD_ORIGINAL_QUAL_BIN,
                TITLE,
                X_LABEL
            ).withComponents(
                // Sample type already shown by colour
                theme(axisTitleX = elementBlank(), axisTextX = elementBlank(), axisTicksX = elementBlank())
            )

            val stackedPlots: CanvasGrid = stackVertically(subplots)
            val annotatedPlots: CanvasCell = annotateAxes(stackedPlots, ROW_FACET_LABEL)
            return annotatedPlots
        }

        private fun qualBinOrder(row: AnyRow): Int
        {
            // Bin values look like 'LOW (0-29)' or 'HIGH (30+)'
            val binName: String = row.getValue<String>(FIELD_ORIGINAL_QUAL_BIN).substringBefore(" ")
            return BaseQualBin.valueOf(binName).ordinal
        }
    }

    object ByTrinucleotideContext : FeaturePlot
    {
        private const val TITLE: String = "BQR by SNV96 context"
        private const val X_LABEL: String = "Mutation context"
        private const val ROW_FACET_LABEL: String = "Sample type"
        private const val COL_SAMPLE_TYPE_DISPLAY_NAME: String = "SampleTypeDisplayName"

        private const val COL_SEPARATOR: String = "Separator"
        private const val MINOR_SEPARATOR_LINETYPE: String = "24"

        // Solid lines where the 5' base changes (every 4 contexts), dashed otherwise. Discrete x positions start at 0
        private val MAJOR_SEPARATORS: List<Double> = listOf(3.5, 7.5, 11.5)
        private val MINOR_SEPARATORS: List<Double> = (0..14).map { it + 0.5 } - MAJOR_SEPARATORS

        override fun create(visData: AnyFrame): Figure
        {
            var plotData: AnyFrame = visData.getPlotDataFor(FeatureType.BQR_PER_SNV96_CONTEXT)
            if(plotData.rowsCount() == 0)
                return MissingDataPlot.create(labs(title = TITLE, x = X_LABEL, y = Y_LABEL))

            validateColumns(plotData, listOf(
                FIELD_READ_TYPE,
                FIELD_STANDARD_MUTATION,
                FIELD_READ_ORIENTATION,
                FIELD_STANDARD_TRINUC_CONTEXT,
                FIELD_ORIGINAL_QUAL_BIN
            ))

            // Only the highest original base quality bin is used
            val qualBin: Any? = plotData[FIELD_ORIGINAL_QUAL_BIN][0]
            val title = "$TITLE, original base quality: $qualBin"

            plotData = plotData.add(COL_SAMPLE_TYPE_DISPLAY_NAME) {
                SAMPLE_TYPE_DISPLAY_NAMES[getValue(COL_SAMPLE_TYPE)]
            }

            val minorSeparators = geomVLine(
                data = mapOf(COL_SEPARATOR to MINOR_SEPARATORS),
                color = COLOR_GRID_LINE,
                linetype = MINOR_SEPARATOR_LINETYPE,
                size = GRID_LINE_SIZE,
                inheritAes = false
            ) {
                xintercept = COL_SEPARATOR
            }

            val subplots: Subplots = createSubplots(
                plotData,
                FIELD_STANDARD_TRINUC_CONTEXT,
                COL_SAMPLE_TYPE_DISPLAY_NAME,
                title,
                X_LABEL
            ).withComponents(
                GridLines.vertical(MAJOR_SEPARATORS) +
                minorSeparators +
                theme(axisTextX = elementText(angle = 90))
            )

            val stackedPlots: CanvasGrid = stackVertically(subplots)
            val annotatedPlots: CanvasCell = annotateAxes(stackedPlots, ROW_FACET_LABEL)
            return annotatedPlots
        }
    }

    private data class Subplots(val plots: List<Plot>, val facetRowCounts: List<Int>)
    {
        fun withComponents(components: Feature): Subplots
        {
            val plotsWithComponents: List<Plot> = plots.map { plot -> plot + components }
            return Subplots(plotsWithComponents, facetRowCounts)
        }
    }

    private fun createSubplots(plotData: AnyFrame, xColumn: String, rowFacetColumn: String, title: String, xLabel: String): Subplots
    {
        // One subplot per consensus type
        val validData: AnyFrame = hideLowCountValues(plotData)

        // Same y limits for all consensus types so that they can be compared
        val yLimits: Pair<Double, Double> = FeatureValuesRange.fromPlotData(validData)
        val yBreaks: List<Double> = innerBreaks(yLimits)

        val readTypeGroups: List<AnyFrame> = validData.groupBy(FIELD_READ_TYPE).groups.values().toList()

        val plots: List<Plot> = readTypeGroups.map { readTypeData ->
            BoxPlot.create(readTypeData, xColumn, yGridLines = listOf(0.0), pointShapeColumn = FIELD_READ_ORIENTATION) +
                    facetGrid(x = FIELD_STANDARD_MUTATION, y = rowFacetColumn, scales = "free_x", xOrder = 0, yOrder = 0) +
                    scaleShapeManual(values = READ_ORIENTATION_SHAPES) +
                    scaleYContinuous(limits = yLimits, breaks = yBreaks, labels = AxisLabels.signed(yBreaks)) +
                    labs(
                        // Title on the first subplot so that it aligns with the plot panel
                        title = title.takeIf { readTypeData === readTypeGroups.first() },
                        subtitle = "Consensus type: ${readTypeData[FIELD_READ_TYPE][0]}",
                        x = xLabel,
                        y = Y_LABEL
                    ) +
                    theme(panelSpacingX = 0, panelSpacingY = 0, axisTitleY = elementBlank())
        }

        val facetRowCounts: List<Int> = readTypeGroups.map { readTypeData -> readTypeData[rowFacetColumn].countDistinct() }

        val subplots = Subplots(plots, facetRowCounts)
        return subplots
    }

    private fun annotateAxes(stackedPlots: CanvasGrid, rowFacetLabel: String): CanvasCell
    {
        val yLabelledPlots: CanvasCell = stackedPlots.annotate(Side.LEFT, Y_LABEL, Y_LABEL_TEXT_THEME, alignToPanel = true)
        val annotatedPlots: CanvasCell = yLabelledPlots.annotate(Side.RIGHT, rowFacetLabel, Y_LABEL_TEXT_THEME, alignToPanel = true)
        return annotatedPlots
    }

    private fun stackVertically(subplots: Subplots): CanvasGrid
    {
        // Height proportional to number of facet rows, so that all panels have the same height
        val stackedPlots: CanvasGrid = CanvasGrid(
            rows = subplots.plots.map { plot -> listOf(plot) },
            widths = listOf(1.0),
            heights = subplots.facetRowCounts.map { facetRowCount -> facetRowCount.toDouble() }
        ).collectXAxis()

        return stackedPlots
    }

    private fun hideLowCountValues(plotData: AnyFrame): AnyFrame
    {
        // Low count features have NaN sample values. Also hide their cohort boxplots

        val percentileColumns: Array<String> = NamedPercentile.entries.map { it.columnName }.toTypedArray()

        val validData: AnyFrame = plotData
            .update(COL_FEATURE_VALUE).where { value -> (value as Double?)?.isNaN() ?: true }.withNull()
            .update(*percentileColumns).where { getValue<Double?>(COL_FEATURE_VALUE) == null }.withNull()

        return validData
    }

    private fun innerBreaks(yLimits: Pair<Double, Double>): List<Double>
    {
        // Drop breaks near panel edges so that labels of touching panels don't overlap

        val margin: Double = 0.1 * (yLimits.second - yLimits.first)
        val lowerBound: Double = yLimits.first + margin
        val upperBound: Double = yLimits.second - margin

        val breaks: List<Double> = LinearAxis(yLimits.first, yLimits.second).breaks
            .filter { it > lowerBound && it < upperBound }

        return breaks
    }
}
