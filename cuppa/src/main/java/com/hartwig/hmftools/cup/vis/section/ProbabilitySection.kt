package com.hartwig.hmftools.cup.vis.section

import com.hartwig.hmftools.common.plot.canvas.CanvasCell
import com.hartwig.hmftools.common.plot.canvas.CanvasPlot
import com.hartwig.hmftools.cup.vis.data.CancerType
import com.hartwig.hmftools.cup.vis.data.ClassifierGroup
import com.hartwig.hmftools.cup.vis.data.ClassifierName
import com.hartwig.hmftools.cup.vis.data.VisDataRow
import com.hartwig.hmftools.cup.vis.heatmap.Heatmap
import com.hartwig.hmftools.cup.vis.heatmap.HeatmapDividers
import com.hartwig.hmftools.cup.vis.heatmap.HeatmapData
import com.hartwig.hmftools.cup.vis.heatmap.HeatmapRect
import com.hartwig.hmftools.cup.vis.heatmap.HeatmapTile
import com.hartwig.hmftools.cup.vis.section.LabelFormatter.roundToDecimalPlaces
import org.jetbrains.letsPlot.geom.geomHLine
import org.jetbrains.letsPlot.intern.Feature
import org.jetbrains.letsPlot.intern.FeatureList
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.scale.guideColorbar
import org.jetbrains.letsPlot.scale.scaleFillGradient

object ProbabilitySection
{
    private const val LOW_SNV_COUNT_THRESHOLD: Int = 50
    private const val PROBABILITY_DECIMAL_PLACES: Int = 2
    private const val SUBTITLE: String = "Cancer group (strips) and subtype (label)"
    private val COLOR_BAR_BREAKS: List<Double> = listOf(0.0, 0.25, 0.5, 0.75, 1.0)
    private val SUPERTYPE_DIVIDER_LINE_TYPE: List<Int> = listOf(10, 10)

    fun create(probabilityRows: List<VisDataRow>, cancerTypes: List<String>, snvCount: Double): HeatmapSection
    {
        val rowsByClassifier: Map<ClassifierName, List<VisDataRow>> = probabilityRows.groupBy { it.classifierName!! }

        val classifiersWithData: List<ClassifierName> = ClassifierName.entries.filter { classifierName ->
            val classifierRows: List<VisDataRow> = rowsByClassifier[classifierName] ?: emptyList()
            classifierRows.any { it.dataValue != null }
        }

        val tiles: MutableList<HeatmapTile> = mutableListOf()
        val classifierLabels: MutableList<String> = mutableListOf()
        val classifierGroupByLabel: MutableMap<String, String> = mutableMapOf()
        val supertypeLabels: MutableList<String> = mutableListOf()

        for(classifierName in classifiersWithData)
        {
            val classifierRows: List<VisDataRow> = rowsByClassifier.getValue(classifierName)
            val classifierGroup: ClassifierGroup = classifierRows.first().classifierGroup!!

            if(classifierName.displayName.contains("COMBINED"))
            {
                val supertypeLabel: String = "(Group) ${classifierName.displayName}"
                classifierLabels.add(supertypeLabel)
                supertypeLabels.add(supertypeLabel)
                classifierGroupByLabel[supertypeLabel] = classifierGroup.name
                tiles.addAll(createSupertypeProbabilityTiles(classifierRows, cancerTypes, supertypeLabel))
            }

            val classifierLabel: String = classifierName.displayName
            classifierLabels.add(classifierLabel)
            classifierGroupByLabel[classifierLabel] = classifierGroup.name

            val classifierTiles: List<HeatmapTile> = classifierRows.map { row ->
                val label: String = if(row.dataValue == null) "" else roundToDecimalPlaces(row.dataValue, PROBABILITY_DECIMAL_PLACES)
                HeatmapTile(xCategory = row.cancerType, yCategory = classifierLabel, fill = row.dataValue, label = label)
            }

            tiles.addAll(classifierTiles)
        }

        val heatmapData: HeatmapData = HeatmapData.create(tiles, xCategories = cancerTypes, yCategories = classifierLabels)

        val heatmapPlot: Plot =
            Heatmap.create(
                heatmapData,
                xLabeller = { LabelFormatter.wrap(CancerType.fromString(it).subtype, LabelFormatter.CANCER_TYPE_LABEL_WRAP_WIDTH) },
                showXLabels = true
            ) +
            HeatmapDividers.horizontal(
                categoryPositions = heatmapData.yCategoryPositions,
                toGroup = { classifierGroupByLabel.getValue(it) }
            ) +
            createSupertypeRowDividers(supertypeLabels, heatmapData.yCategoryPositions) +
            HeatmapDividers.vertical(
                categoryPositions = heatmapData.xCategoryPositions,
                toGroup = { CancerType.fromString(it).supertype }
            ) +
            scaleFillGradient(
                low = "white",
                high = "mediumseagreen",
                limits = Pair(0, 1),
                breaks = COLOR_BAR_BREAKS,
                naValue = Heatmap.NA_FILL,
                name = "Probability",
                guide = guideColorbar(barWidth = Heatmap.LEGEND_KEY_SIZE, barHeight = Heatmap.COLOR_BAR_HEIGHT)
            )

        val heatmap: CanvasCell = CanvasPlot.fromPlot(heatmapPlot)

        val classifierGroupStrips: Plot = SectionStrips.createRowGroupStrip(
            rowLabels = classifierLabels,
            toGroup = { classifierGroupByLabel.getValue(it) }
        )

        val titledSupertypeStrip: CanvasCell = createTitledSupertypeStrip(cancerTypes, snvCount)

        return HeatmapSection(
            heatmap = heatmap,
            leftAnnotation = classifierGroupStrips,
            topAnnotation = titledSupertypeStrip,
            rowCount = classifierLabels.size
        )
    }

    private fun createSupertypeRowDividers(supertypeLabels: List<String>, yCategoryPositions: Map<String, Double>): Feature
    {
        val dividerLayers: List<Feature> = supertypeLabels.flatMap { supertypeLabel ->

            val dividerPosition: Double = yCategoryPositions.getValue(supertypeLabel) - HeatmapRect.HALF_TILE

            val cellBorderMask: Feature = geomHLine(yintercept = dividerPosition, color = "white",
                size = Heatmap.GRID_LINE_SIZE * 2.0)

            val dashedLine: Feature = geomHLine(yintercept = dividerPosition, color = Heatmap.COLOR_CELL_BORDER,
                size = Heatmap.GRID_LINE_SIZE * 2.0, linetype = SUPERTYPE_DIVIDER_LINE_TYPE)

            listOf(cellBorderMask, dashedLine)
        }

        val dividers: Feature = FeatureList(dividerLayers)
        return dividers
    }

    private fun createTitledSupertypeStrip(cancerTypes: List<String>, snvCount: Double): CanvasCell
    {
        // Workaround to simulate `strip.placement = "outside"` from ggplot2,
        // which allows the facet strips to sit between the title and top x-axis text

        val warning: String = if(snvCount < LOW_SNV_COUNT_THRESHOLD)
            " | WARNING: Sample has <$LOW_SNV_COUNT_THRESHOLD SNVs. Predictions may be unreliable"
        else
            ""

        val title: String = "Probabilities by classifier$warning"
        val supertypeStrip: Plot = SectionStrips.createSupertypeStrip(cancerTypes)

        val titledSupertypeStrip: CanvasCell = SectionTitle.annotate(supertypeStrip, title, SUBTITLE)
        return titledSupertypeStrip
    }

    private fun createSupertypeProbabilityTiles(classifierRows: List<VisDataRow>, cancerTypes: List<String>, supertypeLabel: String): List<HeatmapTile>
    {
        val probabilityByCancerType: Map<String, Double?> = classifierRows.associate {
            Pair(it.cancerType, it.dataValue)
        }

        val cancerTypesBySupertype: Map<String, List<String>> = cancerTypes.groupBy { CancerType.fromString(it).supertype }

        val tiles: MutableList<HeatmapTile> = mutableListOf()

        for(supertypeCancerTypes in cancerTypesBySupertype.values)
        {
            val probabilities: List<Double> = supertypeCancerTypes.mapNotNull { probabilityByCancerType[it] }
            val summedProbability: Double = probabilities.sum()
            val label: String = roundToDecimalPlaces(summedProbability, PROBABILITY_DECIMAL_PLACES)

            val tile = HeatmapTile(
                xCategory = supertypeCancerTypes.first(),
                yCategory = supertypeLabel,
                fill = summedProbability,
                label = label,
                xEndCategory = supertypeCancerTypes.last()
            )
            tiles.add(tile)
        }

        return tiles
    }
}
