package com.hartwig.hmftools.qsee.vis.feature

import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_VALUE
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_SAMPLE_TYPE
import com.hartwig.hmftools.qsee.feature.FeatureType
import com.hartwig.hmftools.qsee.feature.category.MissedGeneVariantPrep.FIELD_GENE
import com.hartwig.hmftools.qsee.vis.core.FeatureValuesRange
import com.hartwig.hmftools.common.plot.axis.LinearAxis
import com.hartwig.hmftools.qsee.vis.core.BoxPlot
import com.hartwig.hmftools.qsee.vis.core.MissingDataPlot
import com.hartwig.hmftools.qsee.vis.data.getPlotDataFor
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.kotlinx.dataframe.api.add
import org.jetbrains.kotlinx.dataframe.api.concat
import org.jetbrains.kotlinx.dataframe.api.filter
import org.jetbrains.kotlinx.dataframe.api.getValue
import org.jetbrains.kotlinx.dataframe.api.groupBy
import org.jetbrains.kotlinx.dataframe.api.sortByDesc
import org.jetbrains.kotlinx.dataframe.api.take
import org.jetbrains.letsPlot.coord.coordFlip
import org.jetbrains.letsPlot.facet.facetWrap
import org.jetbrains.letsPlot.intern.FeatureList
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.label.labs
import org.jetbrains.letsPlot.scale.scaleXDiscrete
import org.jetbrains.letsPlot.scale.scaleYContinuous
import org.jetbrains.letsPlot.themes.elementBlank
import org.jetbrains.letsPlot.themes.elementText
import org.jetbrains.letsPlot.themes.theme
import kotlin.math.round

object MissedGeneVariantPlot : FeaturePlot
{
    private const val MIN_MISSED_VARIANT_LIKELIHOOD: Double = 0.02
    private const val TOP_GENES_PER_SAMPLE_TYPE: Int = 20
    private const val MAX_GENES_PER_PANEL: Int = TOP_GENES_PER_SAMPLE_TYPE / 2
    private const val SPLIT_GENE_LABEL_SIZE: Double = 12.0

    private const val COL_GENE_GROUP: String = "GeneGroup"

    override fun create(visData: AnyFrame): Plot
    {
        val plotLabels: FeatureList = labs(
            title = "Genes with potential missed variants",
            x = "Genes (top $TOP_GENES_PER_SAMPLE_TYPE per sample type)",
            y = "Missed variant likelihood (>${(MIN_MISSED_VARIANT_LIKELIHOOD * 100).toInt()}%)"
        )

        val plotData: AnyFrame = visData.getPlotDataFor(FeatureType.MISSED_VARIANT_LIKELIHOOD)
        if(plotData.rowsCount() == 0)
            return MissingDataPlot.create(plotLabels)

        validateColumns(plotData, listOf(FIELD_GENE))

        val topGeneData: AnyFrame = selectTopGenes(plotData)
        val genes: List<String> = topGeneData[FIELD_GENE].values().map { it as String }.distinct()

        val yMax: Double = if(topGeneData.rowsCount() == 0) 0.0 else FeatureValuesRange.fromPlotData(topGeneData).second
        val yAxis = LinearAxis(0.0, yMax)

        val hasTooManyGenes: Boolean = genes.size > MAX_GENES_PER_PANEL
        var plot: Plot = if(hasTooManyGenes)
            splitGenesPlot(topGeneData, genes, yAxis.breaks)
        else
            BoxPlot.create(topGeneData, FIELD_GENE, yGridLines = yAxis.breaks)

        plot += scaleXDiscrete(reverse = true)
        plot += scaleYContinuous(breaks = yAxis.breaks, limits = yAxis.limits, expand = yAxis.expand, format = "~%")
        plot += coordFlip()

        return plot + plotLabels
    }

    private fun selectTopGenes(plotData: AnyFrame): AnyFrame
    {
        val likelyMissedData: AnyFrame = plotData.filter { it.getValue<Double>(COL_FEATURE_VALUE) >= MIN_MISSED_VARIANT_LIKELIHOOD }

        if(likelyMissedData.rowsCount() == 0)
            return likelyMissedData

        val topGeneData: AnyFrame = likelyMissedData
                .groupBy(COL_SAMPLE_TYPE)
                .updateGroups { it.sortByDesc(COL_FEATURE_VALUE).take(TOP_GENES_PER_SAMPLE_TYPE) }
                .concat()
                .sortByDesc(COL_FEATURE_VALUE)

        return topGeneData
    }

    private fun splitGenesPlot(plotData: AnyFrame, genes: List<String>, yBreaks: List<Double>): Plot
    {
        val midpoint: Double = round(genes.size / 2.0)
        val splitGeneData: AnyFrame = plotData.add(COL_GENE_GROUP) {
            val geneNumber: Int = genes.indexOf(getValue(FIELD_GENE)) + 1
            if(geneNumber > midpoint) 1 else 0
        }

        val plot: Plot = BoxPlot.create(splitGeneData, FIELD_GENE, yGridLines = yBreaks) +
                facetWrap(facets = COL_GENE_GROUP, ncol = 2, scales = "free") +
                theme(
                    stripText = elementBlank(),
                    stripBackground = elementBlank(),
                    axisTextX = elementText(size = SPLIT_GENE_LABEL_SIZE),
                    axisTextY = elementText(angle = 30, hjust = 1, vjust = 1),
                )

        return plot
    }
}
