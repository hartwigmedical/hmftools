package com.hartwig.hmftools.cup.vis.heatmap

import org.junit.Assert.assertEquals
import org.junit.Test

class HeatmapDataTest
{
    private val tiles: List<HeatmapTile> = listOf(
        HeatmapTile("Anogenital",    "dna_combined", 0.1, "A"),
        HeatmapTile("Breast: Other", "dna_combined", 0.2, "B", xEndCategory = "Breast: TNBC"),
        HeatmapTile("Anogenital",    "gen_pos",      0.3, "C"),
        HeatmapTile("Breast: Other", "gen_pos",      0.4, "D"),
        HeatmapTile("Breast: TNBC",  "gen_pos",      0.5, "E"),
    )

    private val heatmapData: HeatmapData = HeatmapData.create(
        tiles,
        xCategories = listOf("Anogenital", "Breast: Other", "Breast: TNBC"),
        yCategories = listOf("dna_combined", "gen_pos"),
    )

    @Test
    fun tilesFormExpectedLayout()
    {
        val expectedLayout: List<String> = listOf(
            "ABB",
            "CDE",
        )

        val actualLayout: List<String> = layoutOf(heatmapData)

        assertEquals(expectedLayout, actualLayout)
    }

    private fun layoutOf(heatmapData: HeatmapData): List<String>
    {
        val rects: List<HeatmapRect> = heatmapData.tiles.map { HeatmapRect.fromTile(it, heatmapData.xCategoryPositions, heatmapData.yCategoryPositions) }

        val layout: MutableList<String> = mutableListOf()

        for(yPosition in heatmapData.yCategoryPositions.values)
        {
            val rowLabels: StringBuilder = StringBuilder()

            for(xPosition in heatmapData.xCategoryPositions.values)
            {
                val rect: HeatmapRect = rects.single {
                    xPosition in it.xMin..it.xMax &&
                    yPosition in it.yMin..it.yMax
                }
                rowLabels.append(rect.label)
            }

            layout.add(rowLabels.toString())
        }

        return layout
    }
}
