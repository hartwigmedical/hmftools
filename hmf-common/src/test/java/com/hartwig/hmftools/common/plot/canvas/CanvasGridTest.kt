package com.hartwig.hmftools.common.plot.canvas

import org.jetbrains.letsPlot.letsPlot
import org.junit.Assert.assertEquals
import org.junit.Test

class CanvasGridTest
{
    @Test
    fun gridDecorationSizesAreMaxOfOuterCells()
    {
        val topLeft:     CanvasPlot = testPlot(Decorations(left = 1.0, top = 1.0, right = 9.0, bottom = 9.0))
        val topRight:    CanvasPlot = testPlot(Decorations(left = 9.0, top = 2.0, right = 1.0, bottom = 9.0))
        val bottomLeft:  CanvasPlot = testPlot(Decorations(left = 2.0, top = 9.0, right = 9.0, bottom = 1.0))
        val bottomRight: CanvasPlot = testPlot(Decorations(left = 9.0, top = 9.0, right = 2.0, bottom = 2.0))

        val grid = CanvasGrid(
            rows = listOf(
                listOf(topLeft, topRight),
                listOf(bottomLeft, bottomRight)
            )
        )

        val expectedDecorations = Decorations(left = 2.0, top = 2.0, right = 2.0, bottom = 2.0)

        assertEquals(expectedDecorations, grid.decorations)
    }

    @Test
    fun freeSidesSkippedDuringGridDecorationSizesCalc()
    {
        val oneFreeColumn = CanvasGrid(
            rows = listOf(
                listOf(testPlot(leftDecoration(2.0), freeSides = setOf(Side.LEFT))),
                listOf(testPlot(leftDecoration(1.0)))
            )
        )

        val allFreeColumn = CanvasGrid(
            rows = listOf(
                listOf(testPlot(leftDecoration(2.0), freeSides = setOf(Side.LEFT))),
                listOf(testPlot(leftDecoration(1.0), freeSides = setOf(Side.LEFT)))
            )
        )

        val actualLeftDecorations: List<Double> = listOf(
            oneFreeColumn.decorations.left,
            allFreeColumn.decorations.left
        )

        val expectedLeftDecorations: List<Double> = listOf(1.0, 0.0)

        assertEquals(expectedLeftDecorations, actualLeftDecorations)
    }

    private fun leftDecoration(left: Double): Decorations
    {
        return Decorations(left = left, top = 0.0, right = 0.0, bottom = 0.0)
    }

    private fun testPlot(decorations: Decorations, freeSides: Set<Side> = emptySet()): CanvasPlot
    {
        return CanvasPlot(plot = letsPlot(), decorations = decorations, freeSides = freeSides)
    }
}
