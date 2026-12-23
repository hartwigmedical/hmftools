package com.hartwig.hmftools.cup.vis.heatmap

import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.kotlinx.dataframe.api.toDataFrame
import org.jetbrains.kotlinx.dataframe.api.toMap
import org.jetbrains.letsPlot.font.fontFamilyInfo
import org.jetbrains.letsPlot.geom.geomRect
import org.jetbrains.letsPlot.geom.geomText
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.letsPlot
import org.jetbrains.letsPlot.scale.scaleXContinuous
import org.jetbrains.letsPlot.scale.scaleYContinuous
import org.jetbrains.letsPlot.themes.elementBlank
import org.jetbrains.letsPlot.themes.elementLine
import org.jetbrains.letsPlot.themes.elementRect
import org.jetbrains.letsPlot.themes.elementText
import org.jetbrains.letsPlot.themes.theme

object Heatmap
{
    const val COLOR_CELL_BORDER: String = "lightgrey"
    const val COLOR_GROUP_LINE: String = "black"
    const val GROUP_LINE_SIZE: Double = 1.0
    const val GRID_LINE_SIZE: Double = 0.5
    const val LEGEND_KEY_SIZE: Double = 60.0
    const val COLOR_BAR_HEIGHT: Double = 300.0
    const val NA_FILL: String = "grey95"

    private const val FONT_FAMILY: String = "sans-serif"
    private const val FONT_WIDTH_CORRECTION: Double = 0.9

    private const val GEOM_LINE_SIZE_TO_PX: Double = 2.2
    private const val COLOR_TICK: String = "black"
    private const val LEGEND_TICK_SIZE: Double = 2.0
    private const val AXIS_TICK_SIZE: Double = 3.0
    private const val LEGEND_TICK_LENGTH: Double = 10.0
    private const val AXIS_TICK_LENGTH: Double = 15.0
    private const val AXIS_TEXT_MARGIN: Double = 10.0
    private const val LEGEND_SPACING: Double = 30.0
    private const val CELL_TEXT_SIZE: Double = 15.0
    private const val LABEL_PADDING: Double = 0.05
    private const val TEXT_SIZE: Double = 34.0
    private const val LEGEND_TITLE_SIZE: Double = 38.0

    enum class CellTextAlignment(val xColumn: String, val hjust: Double, val nudgeX: Double)
    {
        LEFT(HeatmapRect::xMin.name, 0.0, LABEL_PADDING),
        CENTER(HeatmapRect::xCenter.name, 0.5, 0.0),
        RIGHT(HeatmapRect::xMax.name, 1.0, -LABEL_PADDING)
    }

    fun create(
        heatmapData: HeatmapData,
        xLabeller: (String) -> String = { it },
        yLabeller: (String) -> String = { it },
        cellBorderColor: String = COLOR_CELL_BORDER,
        cellBorderSize: Double = GRID_LINE_SIZE,
        showOuterBorder: Boolean = true,
        showXLabels: Boolean = false,
        showYLabels: Boolean = true,
        cellTextAlignment: CellTextAlignment = CellTextAlignment.CENTER,
    ): Plot
    {
        val rects: List<HeatmapRect> = heatmapData.tiles.map { HeatmapRect.fromTile(it, heatmapData.xCategoryPositions, heatmapData.yCategoryPositions) }
        val rectFrame: AnyFrame = rects.toDataFrame()

        var plot: Plot = letsPlot(rectFrame.toMap())

        plot += geomRect(color = cellBorderColor, size = cellBorderSize) {
            xmin = HeatmapRect::xMin.name
            xmax = HeatmapRect::xMax.name
            ymin = HeatmapRect::yMin.name
            ymax = HeatmapRect::yMax.name
            fill = HeatmapRect::fill.name
        }

        plot += geomText(size = CELL_TEXT_SIZE, hjust = cellTextAlignment.hjust, nudgeX = cellTextAlignment.nudgeX) {
            x = cellTextAlignment.xColumn
            y = HeatmapRect::yCenter.name
            label = HeatmapRect::label.name
        }

        val xBreaks: List<Double> = heatmapData.xCategoryPositions.values.toList()
        val xLabels: List<String> = heatmapData.xCategoryPositions.keys.map(xLabeller)
        val xLimits: Pair<Double, Double> = limits(heatmapData.xCategoryPositions)

        val yBreaks: List<Double> = heatmapData.yCategoryPositions.values.toList()
        val yLabels: List<String> = heatmapData.yCategoryPositions.keys.map(yLabeller)
        val yLimits: Pair<Double, Double> = limits(heatmapData.yCategoryPositions)

        plot += scaleXContinuous(breaks = xBreaks, labels = xLabels, limits = xLimits, expand = listOf(0.0, 0.0), position = "top")
        plot += scaleYContinuous(breaks = yBreaks, labels = yLabels, limits = yLimits, expand = listOf(0.0, 0.0))

        plot += theme(
            text = elementText(size = TEXT_SIZE),
            legendTitle = elementText(size = LEGEND_TITLE_SIZE),
            panelGrid = elementBlank(),
            panelBackground = elementBlank(),
            axisTitle = elementBlank(),
            axisLine = elementBlank(),
            legendKey = elementRect(color = COLOR_GROUP_LINE, size = GRID_LINE_SIZE),
            legendKeySize = LEGEND_KEY_SIZE,
            legendBoxSpacing = LEGEND_SPACING,
            legendTicks = elementLine(color = COLOR_TICK, size = LEGEND_TICK_SIZE),
            legendTicksLength = LEGEND_TICK_LENGTH,
            axisTicksX = elementLine(color = COLOR_TICK, size = AXIS_TICK_SIZE),
            axisTicksY = elementLine(color = COLOR_TICK, size = AXIS_TICK_SIZE),
            axisTicksLength = AXIS_TICK_LENGTH,
            axisTextX = elementText(angle = 90, hjust = 0.5, vjust = 0, margin = listOf(0, 0, AXIS_TEXT_MARGIN, 0)),
            axisTextY = elementText(margin = listOf(0, AXIS_TEXT_MARGIN, 0, 0)),
        )

        plot += fontFamilyInfo(FONT_FAMILY, widthCorrection = FONT_WIDTH_CORRECTION)

        val groupLineWidth: Double = GROUP_LINE_SIZE * GEOM_LINE_SIZE_TO_PX

        if(showOuterBorder)
            plot += theme(panelBorder = elementRect(color = COLOR_GROUP_LINE, size = groupLineWidth))

        if(!showXLabels)
            plot += theme(axisTextX = elementBlank(), axisTicksX = elementBlank())

        if(!showYLabels)
            plot += theme(axisTextY = elementBlank(), axisTicksY = elementBlank())

        return plot
    }

    private fun limits(categoryPositions: Map<String, Double>): Pair<Double, Double>
    {
        val min: Double = -HeatmapRect.HALF_TILE
        val max: Double = categoryPositions.size - HeatmapRect.HALF_TILE
        return Pair(min, max)
    }
}
