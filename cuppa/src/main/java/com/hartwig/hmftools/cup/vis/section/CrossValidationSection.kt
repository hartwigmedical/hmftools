package com.hartwig.hmftools.cup.vis.section

import com.hartwig.hmftools.common.plot.canvas.CanvasCell
import com.hartwig.hmftools.cup.vis.data.CancerType
import com.hartwig.hmftools.cup.vis.data.ClassifierName
import com.hartwig.hmftools.cup.vis.data.VisDataRow
import com.hartwig.hmftools.cup.vis.heatmap.Heatmap
import com.hartwig.hmftools.cup.vis.heatmap.HeatmapDividers
import com.hartwig.hmftools.cup.vis.heatmap.HeatmapData
import com.hartwig.hmftools.cup.vis.heatmap.HeatmapTile
import com.hartwig.hmftools.cup.vis.section.LabelFormatter.roundToDecimalPlaces
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.scale.guideColorbar
import org.jetbrains.letsPlot.scale.scaleFillGradientN

object CrossValidationSection
{
    private const val COLOR_BAR_HEIGHT: Double = 120.0
    private val COLOR_BAR_BREAKS: List<Double> = listOf(0.0, 0.5, 1.0)

    private enum class PerformanceMetric(val displayName: String, val decimalPlaces: Int)
    {
        N_TOTAL("Total no. of samples", 0),
        RECALL("Recall (prop. of total correct)", 2),
        PRECISION("Precision (prop. of predicted correct)", 2);

        companion object
        {
            fun fromString(fileValue: String): PerformanceMetric = valueOf(fileValue.uppercase())
        }
    }

    fun create(performanceRows: List<VisDataRow>, cancerTypes: List<String>): HeatmapSection
    {
        val sampleCounts: List<Double> = performanceRows
            .filter { PerformanceMetric.fromString(it.featureName!!) == PerformanceMetric.N_TOTAL }
            .map { it.dataValue!! }

        val maxSampleCount: Double = sampleCounts.max()

        val tiles: MutableList<HeatmapTile> = mutableListOf()

        for(row in performanceRows)
        {
            val metric: PerformanceMetric = PerformanceMetric.fromString(row.featureName!!)
            val metricValue: Double = row.dataValue!!
            val cancerType: String = row.cancerType

            val fill: Double = if(metric == PerformanceMetric.N_TOTAL)
                metricValue / maxSampleCount
            else
                metricValue

            val label: String = roundToDecimalPlaces(metricValue, metric.decimalPlaces)

            val tile = HeatmapTile(xCategory = cancerType, yCategory = metric.displayName, fill = fill, label = label)

            tiles.add(tile)
        }

        val metricLabels: List<String> = PerformanceMetric.entries.map { it.displayName }
        val metricGroupByLabel: Map<String, String> = metricLabels.associateWith { "training set" }

        val heatmapData: HeatmapData = HeatmapData.create(tiles, xCategories = cancerTypes, yCategories = metricLabels)

        val heatmapPlot: Plot =
            Heatmap.create(
                heatmapData,
                xLabeller = { LabelFormatter.wrap(CancerType.fromString(it).subtype, LabelFormatter.CANCER_TYPE_LABEL_WRAP_WIDTH) }
            ) +
            HeatmapDividers.vertical(
                categoryPositions = heatmapData.xCategoryPositions,
                toGroup = { CancerType.fromString(it).supertype }
            ) +
            HeatmapDividers.horizontal(
                categoryPositions = heatmapData.yCategoryPositions,
                toGroup = { metricGroupByLabel.getValue(it) }
            ) +
            scaleFillGradientN(
                colors = listOf("white", "#FFFEDC", "#76C99B"),
                limits = Pair(0, 1),
                breaks = COLOR_BAR_BREAKS,
                naValue = Heatmap.NA_FILL,
                name = "Metric value",
                guide = guideColorbar(barWidth = Heatmap.LEGEND_KEY_SIZE, barHeight = COLOR_BAR_HEIGHT)
            )

        val title: String = "${ClassifierName.DNA_COMBINED.displayName}: Training set performance"
        val heatmap: CanvasCell = SectionTitle.annotate(heatmapPlot, title)

        val metricGroupStrips: Plot = SectionStrips.createRowGroupStrip(
            rowLabels = metricLabels,
            toGroup = { metricGroupByLabel.getValue(it) }
        )

        return HeatmapSection(
            heatmap = heatmap,
            leftAnnotation = metricGroupStrips,
            rowCount = metricLabels.size
        )
    }
}
