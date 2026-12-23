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
import org.jetbrains.letsPlot.scale.scaleFillManual

object SignatureSection
{
    private const val SIGNATURE_COUNT_DECIMAL_PLACES: Int = 0
    private const val SIGNATURE_PERCENT_DECIMAL_PLACES: Int = 2

    private enum class QuantileBin(val label: String, val color: String)
    {
        BELOW("<0 (below expected)", "#B4EEEE"),
        EXPECTED(">0 - 0.95 (in expected range)", "#C9E7CD"),
        ABOVE("0.95 - 1.2 (above expected)", "#F5DFDF"),
        WELL_ABOVE(">1.2 (well above expected)", "#E8B6B6");

        companion object
        {
            fun fromQuantile(quantile: Double): QuantileBin?
            {
                val bin: QuantileBin? = when
                {
                    quantile < -0.004 -> BELOW
                    quantile < 0.004 -> null
                    quantile < 0.95 -> EXPECTED
                    quantile < 1.2 -> ABOVE
                    else -> WELL_ABOVE
                }
                return bin
            }
        }
    }

    fun create(signatureRows: List<VisDataRow>, cancerTypes: List<String>, snvCount: Double): HeatmapSection
    {
        val tiles: MutableList<HeatmapTile> = mutableListOf()
        val signatureLabels: MutableList<String> = mutableListOf()

        for(row in signatureRows)
        {
            val signatureName: String = row.featureName!!
            val signatureCount: Double = row.featureValue!!

            val displayName: String = signatureName.replaceFirst("SBS", "Sig").replace("_", " ")
            val countLabel: String = roundToDecimalPlaces(signatureCount, SIGNATURE_COUNT_DECIMAL_PLACES)
            val percentLabel: String = roundToDecimalPlaces(signatureCount / snvCount * 100, SIGNATURE_PERCENT_DECIMAL_PLACES)
            val signatureLabel: String = "$displayName = $countLabel ($percentLabel%)"

            val quantile: Double = row.dataValue!!
            val cancerType: String = row.cancerType
            val tile = HeatmapTile(
                xCategory = cancerType,
                yCategory = signatureLabel,
                fill = QuantileBin.fromQuantile(quantile)?.label,
                label = formatSignatureQuantile(quantile)
            )

            tiles.add(tile)
            signatureLabels.add(signatureLabel)
        }

        val distinctSignatureLabels: List<String> = signatureLabels.distinct()
        val signatureGroupByLabel: Map<String, String> = distinctSignatureLabels.associateWith { "signature" }

        val heatmapData: HeatmapData = HeatmapData.create(tiles, xCategories = cancerTypes, yCategories = distinctSignatureLabels)

        val heatmapPlot: Plot =
            Heatmap.create(
                heatmapData,
                xLabeller = { LabelFormatter.wrap(CancerType.fromString(it).subtype, LabelFormatter.CANCER_TYPE_LABEL_WRAP_WIDTH) },
                cellBorderColor = "grey50"
            ) +
            HeatmapDividers.vertical(
                categoryPositions = heatmapData.xCategoryPositions,
                toGroup = { CancerType.fromString(it).supertype }
            ) +
            HeatmapDividers.horizontal(
                categoryPositions = heatmapData.yCategoryPositions,
                toGroup = { signatureGroupByLabel.getValue(it) }
            ) +
            scaleFillManual(
                values = QuantileBin.entries.associate { it.label to it.color },
                naValue = Heatmap.NA_FILL,
                name = "Quantile in subtype cohort"
            )

        val title: String = "${ClassifierName.SNV96.displayName}: Mutational signatures"
        val heatmap: CanvasCell = SectionTitle.annotate(heatmapPlot, title)

        val signatureGroupStrips: Plot = SectionStrips.createRowGroupStrip(
            rowLabels = distinctSignatureLabels,
            toGroup = { signatureGroupByLabel.getValue(it) }
        )

        return HeatmapSection(
            heatmap = heatmap,
            leftAnnotation = signatureGroupStrips,
            rowCount = distinctSignatureLabels.size
        )
    }

    private fun formatSignatureQuantile(quantile: Double): String
    {
        val label: String = when
        {
            quantile.isInfinite() -> if(quantile > 0) "Inf" else "-Inf"
            quantile >= 10000 || quantile < -10000 -> String.format("%.0e", quantile)
            quantile >= 10 || quantile < -10 -> roundToDecimalPlaces(quantile, 0)
            quantile >= 1 || quantile < -1 -> roundToDecimalPlaces(quantile, 1)
            else -> roundToDecimalPlaces(quantile, 2)
        }
        return label
    }
}
