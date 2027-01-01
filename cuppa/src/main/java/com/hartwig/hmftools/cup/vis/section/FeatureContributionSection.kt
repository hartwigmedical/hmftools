package com.hartwig.hmftools.cup.vis.section

import com.hartwig.hmftools.common.plot.canvas.CanvasCell
import com.hartwig.hmftools.cup.prep.ItemType
import com.hartwig.hmftools.cup.vis.data.CancerType
import com.hartwig.hmftools.cup.vis.data.ClassifierName
import com.hartwig.hmftools.cup.vis.data.VisDataRow
import com.hartwig.hmftools.cup.vis.heatmap.Heatmap
import com.hartwig.hmftools.cup.vis.heatmap.HeatmapDividers
import com.hartwig.hmftools.cup.vis.heatmap.HeatmapData
import com.hartwig.hmftools.cup.vis.heatmap.HeatmapTile
import com.hartwig.hmftools.cup.vis.section.LabelFormatter.roundToDecimalPlaces
import com.hartwig.hmftools.cup.vis.section.LabelFormatter.roundToSignificantDigits
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.scale.guideColorbar
import org.jetbrains.letsPlot.scale.scaleFillGradient2

object FeatureContributionSection
{
    private const val EVENT_FEATURE_DECIMAL_PLACES: Int = 1
    private const val EVENT_FEATURE_ABSENT_VALUE: Double = -1e-8
    private const val EVENT_FEATURE_ABSENT_LABEL: String = "absent"

    fun create(featureRows: List<VisDataRow>, cancerTypes: List<String>): HeatmapSection
    {
        val tiles: MutableList<HeatmapTile> = mutableListOf()
        val featureTypeByLabel: MutableMap<String, String> = mutableMapOf()

        for(row in featureRows)
        {
            val featureName: String = row.featureName!!
            val featureValue: Double = row.featureValue!!

            val featureTypeName: String = featureName.substringBefore(".")
            val featureType: ItemType = ItemType.entries.first { it.subType == featureTypeName }
            val featureLabel: String = formatFeatureLabel(featureType, featureName.substringAfter("."), featureValue)

            val featureTypeDisplayName: String = when(featureType)
            {
                ItemType.DRIVER, ItemType.FUSION, ItemType.VIRUS -> "${featureType.subType} (DL)"
                else -> featureType.subType
            }
            featureTypeByLabel[featureLabel] = featureTypeDisplayName

            val oddsRatio: Double = row.dataValue!!
            val cancerType: String = row.cancerType
            val tile = HeatmapTile(xCategory = cancerType, yCategory = featureLabel, fill = oddsRatio, label = formatOddsRatio(oddsRatio))
            tiles.add(tile)
        }

        val featureTypeOrder: List<String> = featureTypeByLabel.values.distinct()
        val featureLabels: List<String> = featureTypeByLabel.keys.sortedBy { featureTypeOrder.indexOf(featureTypeByLabel.getValue(it)) }

        val heatmapData: HeatmapData = HeatmapData.create(tiles, xCategories = cancerTypes, yCategories = featureLabels)

        val oddsRatios: List<Double> = featureRows.map { it.dataValue!! }
        val upperLimit: Double = maxOf(oddsRatios.max(), 1 / oddsRatios.min())
        val lowerLimit: Double = minOf(oddsRatios.min(), 1 / oddsRatios.max())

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
                toGroup = { featureTypeByLabel.getValue(it) }
            ) +
            scaleFillGradient2(
                low = "indianred",
                mid = "white",
                high = "mediumseagreen",
                midpoint = 0,
                limits = Pair(lowerLimit, upperLimit),
                trans = "log10",
                name = "Odds ratio\n(subtype / not subtype)",
                guide = guideColorbar(barWidth = Heatmap.LEGEND_KEY_SIZE, barHeight = Heatmap.COLOR_BAR_HEIGHT)
            )

        val title = "${ClassifierName.EVENT.displayName}: Feature contributions"
        val heatmap: CanvasCell = SectionTitle.annotate(heatmapPlot, title)

        val featureTypeStrips: Plot = SectionStrips.createRowGroupStrip(
            rowLabels = featureLabels,
            toGroup = { featureTypeByLabel.getValue(it) }
        )

        return HeatmapSection(
            heatmap = heatmap,
            leftAnnotation = featureTypeStrips,
            rowCount = featureLabels.size
        )
    }

    private fun formatFeatureLabel(featureType: ItemType, featureName: String, featureValue: Double): String
    {
        val displayName: String = when(featureType)
        {
            ItemType.DRIVER -> featureName.replaceFirst(".", " ")
            ItemType.FUSION -> featureName.replaceFirst("_", "-")
            ItemType.SAMPLE_TRAIT, ItemType.TUMOR_MUTATIONAL_BURDEN, ItemType.SV_COUNT -> featureName.replace("_", " ")
            else -> featureName
        }

        val valueLabel: String = when
        {
            featureValue == EVENT_FEATURE_ABSENT_VALUE -> EVENT_FEATURE_ABSENT_LABEL
            featureType == ItemType.SAMPLE_TRAIT -> (featureValue == 1.0).toString().uppercase()
            else -> roundToDecimalPlaces(featureValue, EVENT_FEATURE_DECIMAL_PLACES)
        }

        if(featureType == ItemType.DRIVER)
            return "$displayName ($valueLabel)"
        else
            return "$displayName = $valueLabel"
    }

    private fun formatOddsRatio(oddsRatio: Double): String
    {
        val label: String = when
        {
            oddsRatio >= 10000 -> String.format("%.1e", oddsRatio)
            oddsRatio >= 10 -> roundToDecimalPlaces(oddsRatio, 0)
            oddsRatio >= 1 -> roundToDecimalPlaces(oddsRatio, 1)
            oddsRatio >= 0.01 -> roundToSignificantDigits(oddsRatio, 1)
            else -> String.format("%.0e", oddsRatio)
        }

        if(label == "1")
            return ""

        val shortExponentLabel: String = label.replace("-0", "-").replace("+0", "")
        return shortExponentLabel
    }
}
