package com.hartwig.hmftools.qsee.vis.patchwork

import org.jetbrains.letsPlot.Figure
import org.jetbrains.letsPlot.commons.geometry.DoubleRectangle
import org.jetbrains.letsPlot.commons.interval.DoubleSpan
import org.jetbrains.letsPlot.intern.Feature
import org.jetbrains.letsPlot.themes.elementBlank
import org.jetbrains.letsPlot.themes.theme

class PatchworkGrid(
    rows: List<List<Figure>>,
    val widths: List<Double> = List(rows.first().size) { 1.0 },
    val heights: List<Double> = List(rows.size) { 1.0 },
    val cellSpacing: Double = DEFAULT_CELL_SPACING
) : PatchworkCell
{
    private val plotRows: List<List<PatchworkCell>> = rows.map { rowFigures ->
        rowFigures.map { figure -> PatchworkCell.fromFigure(figure) }
    }

    val nrow: Int = plotRows.size
    val ncol: Int = plotRows.first().size

    init
    {
        require(plotRows.all { rowCells -> rowCells.size == ncol }) { "all rows must have $ncol cells" }
        require(widths.size == ncol) { "widths size(${widths.size}) must equal ncol($ncol)" }
        require(heights.size == nrow) { "heights size(${heights.size}) must equal nrow($nrow)" }
    }

    companion object
    {
        const val DEFAULT_CELL_SPACING: Double = 4.0

        private val HIDDEN_X_AXIS: Feature = theme(axisTitleX = elementBlank(), axisTextX = elementBlank(), axisTicksX = elementBlank())
        private val HIDDEN_Y_AXIS: Feature = theme(axisTitleY = elementBlank(), axisTextY = elementBlank(), axisTicksY = elementBlank())
    }

    override val freeSides: Set<Side> = emptySet()

    private val columns: List<List<PatchworkCell>> = transposeRows()

    override val decorations: Decorations = Decorations(
        left = maxDecorationSize(columns.first(), Side.LEFT),
        top = maxDecorationSize(plotRows.first(), Side.TOP),
        right = maxDecorationSize(columns.last(), Side.RIGHT),
        bottom = maxDecorationSize(plotRows.last(), Side.BOTTOM),
    )

    /*
    Anatomy of a grid of plots

    |  LLL[                A                ]R    |    <- plot A
    | | LL[  panel  B  ]RR   LL[  panel  C  ]RR | |    <- nested grid of plots B and C
      :   :            : :   : :            :   :
      :   ^            : :   : :            ^   :      <- a parent grid only aligns with the outermost panel edges of a nested grid
      :   :            : :   : :            :   :
      :   ---length 1--- :   : ---length 2---   :      <- panel lengths
      :   ^............^ :   : ^............^   :      <- panel spans
      ^..................^   ^..................^      <- outer spans

    |    : outer bounds
    [ ]  : panel bounds
    L, R : decorations
    :    : guide lines
    ^..^ : start and end of a span
    */

    override fun alignTo(outerBounds: DoubleRectangle, panelBounds: DoubleRectangle): List<AlignedPlot>
    {
        val leftDecorations: List<Double> = columns.map { columnCells -> maxDecorationSize(columnCells, Side.LEFT) }
        val rightDecorations: List<Double> = columns.map { columnCells -> maxDecorationSize(columnCells, Side.RIGHT) }

        val columnPanelWidths: List<Double> = calcPanelLengths(
            relativePanelLengths = widths,
            leadingDecorations = leftDecorations,
            trailingDecorations = rightDecorations,
            firstToLastPanelLength = panelBounds.width
        )

        val columnPanelSpans: List<DoubleSpan> = calcPanelToSpans(
            panelLengths = columnPanelWidths,
            leadingDecorations = leftDecorations,
            trailingDecorations = rightDecorations,
            firstPanelStart = panelBounds.left
        )

        val columnOuterSpans: List<DoubleSpan> = calcOuterSpans(
            panelSpans = columnPanelSpans,
            leadingDecorations = leftDecorations,
            trailingDecorations = rightDecorations,
            firstToLastOuterSpan = outerBounds.xRange()
        )

        val topDecorations: List<Double> = plotRows.map { rowCells -> maxDecorationSize(rowCells, Side.TOP) }
        val bottomDecorations: List<Double> = plotRows.map { rowCells -> maxDecorationSize(rowCells, Side.BOTTOM) }

        val rowPanelHeights: List<Double> = calcPanelLengths(
            relativePanelLengths = heights,
            leadingDecorations = topDecorations,
            trailingDecorations = bottomDecorations,
            firstToLastPanelLength = panelBounds.height
        )
        val rowPanelSpans: List<DoubleSpan> = calcPanelToSpans(
            panelLengths = rowPanelHeights,
            leadingDecorations = topDecorations,
            trailingDecorations = bottomDecorations,
            firstPanelStart = panelBounds.top
        )
        val rowOuterSpans: List<DoubleSpan> = calcOuterSpans(
            panelSpans = rowPanelSpans,
            leadingDecorations = topDecorations,
            trailingDecorations = bottomDecorations,
            firstToLastOuterSpan = outerBounds.yRange()
        )

        val alignedPlots: MutableList<AlignedPlot> = mutableListOf()
        for(rowIndex in 0 until nrow)
        {
            for(columnIndex in 0 until ncol)
            {
                // A plot, or a grid of plots
                val cell: PatchworkCell = plotRows[rowIndex][columnIndex]

                val cellOuterBounds: DoubleRectangle = DoubleRectangle(
                    xRange = columnOuterSpans[columnIndex],
                    yRange = rowOuterSpans[rowIndex],
                )

                val cellPanelBounds: DoubleRectangle = DoubleRectangle(
                    xRange = columnPanelSpans[columnIndex],
                    yRange = rowPanelSpans[rowIndex],
                )

                val cellAlignedPlots: List<AlignedPlot> = cell.alignTo(cellOuterBounds, cellPanelBounds)

                alignedPlots.addAll(cellAlignedPlots)
            }
        }

        return alignedPlots
    }

    private fun calcPanelLengths(
        relativePanelLengths: List<Double>,
        leadingDecorations: List<Double>,
        trailingDecorations: List<Double>,
        firstToLastPanelLength: Double
    ): List<Double>
    {
        val cellsLength: Double = firstToLastPanelLength + leadingDecorations.first() + trailingDecorations.last()
        val decorationsTotal: Double = leadingDecorations.sum() + trailingDecorations.sum()
        val cellSpacingTotal: Double = cellSpacing * (relativePanelLengths.size - 1)

        val panelsTotalAvailable: Double = cellsLength - decorationsTotal - cellSpacingTotal
        require(panelsTotalAvailable > 0) { "no space left for panels: decorations and cell spacing exceed $cellsLength" }

        val relativePanelLengthsTotal: Double = relativePanelLengths.sum()
        val panelLengths: List<Double> = relativePanelLengths.map { relativePanelLength ->
            panelsTotalAvailable * relativePanelLength / relativePanelLengthsTotal
        }

        return panelLengths
    }

    private fun calcPanelToSpans(
        panelLengths: List<Double>,
        leadingDecorations: List<Double>,
        trailingDecorations: List<Double>,
        firstPanelStart: Double
    ): List<DoubleSpan>
    {
        val panelSpans: MutableList<DoubleSpan> = mutableListOf()
        var panelStart: Double = firstPanelStart
        for(index in panelLengths.indices)
        {
            val panelEnd: Double = panelStart + panelLengths[index]
            panelSpans.add(DoubleSpan(panelStart, panelEnd))

            if(index < panelLengths.size - 1)
                panelStart = panelEnd + trailingDecorations[index] + cellSpacing + leadingDecorations[index + 1]
        }

        return panelSpans
    }

    private fun calcOuterSpans(
        panelSpans: List<DoubleSpan>,
        leadingDecorations: List<Double>,
        trailingDecorations: List<Double>,
        firstToLastOuterSpan: DoubleSpan
    ): List<DoubleSpan>
    {
        val lastIndex: Int = panelSpans.size - 1
        val outerSpans: MutableList<DoubleSpan> = mutableListOf()
        for(index in panelSpans.indices)
        {
            val outerStart: Double = if(index == 0)
                firstToLastOuterSpan.lowerEnd else
                panelSpans[index].lowerEnd - leadingDecorations[index]

            val outerEnd: Double = if(index == lastIndex)
                firstToLastOuterSpan.upperEnd else
                panelSpans[index].upperEnd + trailingDecorations[index]

            outerSpans.add(DoubleSpan(outerStart, outerEnd))
        }

        return outerSpans
    }

    private fun transposeRows(): List<List<PatchworkCell>>
    {
        val columns: MutableList<List<PatchworkCell>> = mutableListOf()
        for(columnIndex in 0 until ncol)
        {
            val columnCells: List<PatchworkCell> = plotRows.map { rowCells -> rowCells[columnIndex] }
            columns.add(columnCells)
        }
        return columns
    }

    private fun maxDecorationSize(cells: List<PatchworkCell>, side: Side): Double
    {
        val alignedCells: List<PatchworkCell> = cells.filter { cell -> side !in cell.freeSides }
        if(alignedCells.isEmpty())
            return 0.0

        val decorationSizes: List<Double> = alignedCells.map { cell -> cell.decorations.size(side) }
        return decorationSizes.max()
    }

    fun collectXAxis(): PatchworkGrid
    {
        // only the bottom plot keeps its x axis

        val lastRowIndex: Int = nrow - 1

        val collectedRows: List<List<PatchworkCell>> = plotRows.mapIndexed { rowIndex, rowCells ->
            if(rowIndex == lastRowIndex)
                rowCells
            else
                rowCells.map { cell -> hideAxis(cell, HIDDEN_X_AXIS) }
        }

        return PatchworkGrid(collectedRows, widths, heights, cellSpacing)
    }

    fun collectYAxis(): PatchworkGrid
    {
        // only the leftmost plot keeps its y axis

        val collectedRows: List<List<PatchworkCell>> = plotRows.map { rowCells ->
            val leftmostCell: PatchworkCell = rowCells.first()
            val otherCells: List<PatchworkCell> = rowCells.drop(1).map { cell -> hideAxis(cell, HIDDEN_Y_AXIS) }
            listOf(leftmostCell) + otherCells
        }

        return PatchworkGrid(collectedRows, widths, heights, cellSpacing)
    }

    private fun hideAxis(cell: PatchworkCell, hiddenAxis: Feature): PatchworkCell
    {
        val hiddenAxisCell: PatchworkCell = when(cell)
        {
            // Nested grids keep their axes
            is PatchworkGrid -> cell

            // Hiding the axis changes the decorations, so measure again
            is PatchworkPlot -> PatchworkPlot
                .fromPlot(cell.plot + hiddenAxis)
                .free(cell.freeSides)
        }
        return hiddenAxisCell
    }
}
