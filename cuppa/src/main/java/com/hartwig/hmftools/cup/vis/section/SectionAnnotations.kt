package com.hartwig.hmftools.cup.vis.section

import com.hartwig.hmftools.common.plot.canvas.CanvasCell
import com.hartwig.hmftools.common.plot.canvas.CanvasPlot
import com.hartwig.hmftools.common.plot.canvas.Side
import com.hartwig.hmftools.cup.vis.data.CancerType
import com.hartwig.hmftools.cup.vis.heatmap.Heatmap
import com.hartwig.hmftools.cup.vis.heatmap.HeatmapData
import com.hartwig.hmftools.cup.vis.heatmap.HeatmapTile
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.scale.scaleFillIdentity
import org.jetbrains.letsPlot.themes.elementText

object SectionTitle
{
    private const val TITLE_SIZE: Double = 45.0
    private const val TITLE_MARGIN_TOP: Double = 20.0
    private const val TITLE_MARGIN_BOTTOM: Double = 20.0
    private const val TITLE_MARGIN_BOTTOM_WITH_SUBTITLE: Double = 5.0

    private const val SUBTITLE_SIZE: Double = 34.0
    private const val SUBTITLE_MARGIN_BOTTOM: Double = 20.0

    fun annotate(plot: Plot, title: String): CanvasCell
    {
        val titleTheme: Map<String, Any> = elementText(
            face = "bold", size = TITLE_SIZE, hjust = 0,
            margin = listOf(TITLE_MARGIN_TOP, 0, TITLE_MARGIN_BOTTOM, 0)
        )

        val cell: CanvasCell = CanvasPlot.fromPlot(plot)
        val titledCell: CanvasCell = cell.annotate(Side.TOP, title, titleTheme, alignToPanel = true)
        return titledCell
    }

    fun annotate(plot: Plot, title: String, subtitle: String): CanvasCell
    {
        val titleTheme: Map<String, Any> = elementText(
            face = "bold", size = TITLE_SIZE, hjust = 0,
            margin = listOf(TITLE_MARGIN_TOP, 0, TITLE_MARGIN_BOTTOM_WITH_SUBTITLE, 0)
        )

        val subtitleTheme: Map<String, Any> = elementText(
            size = SUBTITLE_SIZE, hjust = 0,
            margin = listOf(0, 0, SUBTITLE_MARGIN_BOTTOM, 0)
        )

        val cell: CanvasCell = CanvasPlot.fromPlot(plot)
        val subtitledCell: CanvasCell = cell.annotate(Side.TOP, subtitle, subtitleTheme, alignToPanel = true)
        val titledCell: CanvasCell = subtitledCell.annotate(Side.TOP, title, titleTheme, alignToPanel = true)
        return titledCell
    }
}

object SectionStrips
{
    private const val STRIP_CATEGORY: String = "strip"
    private const val STRIP_FILL: String = "lightgrey"

    fun createSupertypeStrip(cancerTypes: List<String>): Plot
    {
        val cancerTypesBySupertype: Map<String, List<String>> = cancerTypes.groupBy { CancerType.fromString(it).supertype }

        val stripTiles: List<HeatmapTile> = cancerTypesBySupertype
            .filter { it.value.size > 1 }
            .map {
                HeatmapTile(
                    xCategory = it.value.first(),
                    yCategory = STRIP_CATEGORY,
                    fill = STRIP_FILL,
                    label = it.key,
                    xEndCategory = it.value.last(),
                    yEndCategory = STRIP_CATEGORY
                )
            }

        val strip: Plot = createStrip(
            stripTiles = stripTiles,
            xCategories = cancerTypes,
            yCategories = listOf(STRIP_CATEGORY),
            showOuterBorder = false,
            cellTextAlignment = Heatmap.CellTextAlignment.CENTER
        )
        return strip
    }

    fun createRowGroupStrip(rowLabels: List<String>, toGroup: (String) -> String): Plot
    {
        val rowLabelsByGroup: Map<String, List<String>> = rowLabels.groupBy(toGroup)

        val stripTiles: List<HeatmapTile> = rowLabelsByGroup.map {
            HeatmapTile(
                xCategory = STRIP_CATEGORY,
                yCategory = it.value.first(),
                fill = STRIP_FILL,
                label = it.key,
                xEndCategory = STRIP_CATEGORY,
                yEndCategory = it.value.last()
            )
        }

        val strip: Plot = createStrip(
            stripTiles = stripTiles,
            xCategories = listOf(STRIP_CATEGORY),
            yCategories = rowLabels,
            showOuterBorder = true,
            cellTextAlignment = Heatmap.CellTextAlignment.RIGHT
        )
        return strip
    }

    private fun createStrip(
        stripTiles: List<HeatmapTile>,
        xCategories: List<String>,
        yCategories: List<String>,
        showOuterBorder: Boolean,
        cellTextAlignment: Heatmap.CellTextAlignment
    ): Plot
    {
        val heatmapData: HeatmapData = HeatmapData.create(
            stripTiles,
            xCategories = xCategories,
            yCategories = yCategories
        )

        val strip: Plot = Heatmap.create(
            heatmapData,
            cellBorderColor = Heatmap.COLOR_GROUP_LINE,
            cellBorderSize = Heatmap.GROUP_LINE_SIZE,
            showOuterBorder = showOuterBorder,
            cellTextAlignment = cellTextAlignment,
            showXLabels = false,
            showYLabels = false
        ) + scaleFillIdentity()

        return strip
    }
}
