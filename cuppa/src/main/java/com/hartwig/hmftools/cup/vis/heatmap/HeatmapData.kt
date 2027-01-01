package com.hartwig.hmftools.cup.vis.heatmap

data class HeatmapTile(
    val xCategory: String,
    val yCategory: String,
    val fill: Any?,
    val label: String,

    // Used when tile spans multiple cells in the heatmap
    val xEndCategory: String = xCategory,
    val yEndCategory: String = yCategory
)

class HeatmapRect private constructor(
    val xMin: Double,
    val xMax: Double,
    val yMin: Double,
    val yMax: Double,
    val xCenter: Double,
    val yCenter: Double,
    val fill: Any?,
    val label: String
)
{
    companion object
    {
        const val HALF_TILE: Double = 0.5

        fun fromTile(tile: HeatmapTile, xCategoryPositions: Map<String, Double>, yCategoryPositions: Map<String, Double>): HeatmapRect
        {
            val xStartPosition: Double = xCategoryPositions.getValue(tile.xCategory)
            val xEndPosition: Double = xCategoryPositions.getValue(tile.xEndCategory)
            val xMin: Double = minOf(xStartPosition, xEndPosition) - HALF_TILE
            val xMax: Double = maxOf(xStartPosition, xEndPosition) + HALF_TILE

            val yStartPosition: Double = yCategoryPositions.getValue(tile.yCategory)
            val yEndPosition: Double = yCategoryPositions.getValue(tile.yEndCategory)
            val yMin: Double = minOf(yStartPosition, yEndPosition) - HALF_TILE
            val yMax: Double = maxOf(yStartPosition, yEndPosition) + HALF_TILE

            val xCenter: Double = (xMin + xMax) / 2
            val yCenter: Double = (yMin + yMax) / 2

            return HeatmapRect(xMin, xMax, yMin, yMax, xCenter, yCenter, tile.fill, tile.label)
        }
    }
}

class HeatmapData private constructor(
    val tiles: List<HeatmapTile>,
    val xCategoryPositions: Map<String, Double>,
    val yCategoryPositions: Map<String, Double>
)
{
    companion object
    {
        fun create(
            tiles: List<HeatmapTile>,
            xCategories: List<String>? = null,
            yCategories: List<String>? = null
        ): HeatmapData
        {
            val xCategories: List<String> = xCategories ?: tiles.map { it.xCategory }.distinct()
            val yCategories: List<String> = yCategories ?: tiles.map { it.yCategory }.distinct()

            val xCategoryPositions: Map<String, Double> = calcCategoryPositions(xCategories, reversed = false)
            val yCategoryPositions: Map<String, Double> = calcCategoryPositions(yCategories, reversed = true)

            return HeatmapData(tiles, xCategoryPositions, yCategoryPositions)
        }

        private fun calcCategoryPositions(categories: List<String>, reversed: Boolean): Map<String, Double>
        {
            val categoryPositions: Map<String, Double> = categories.associateWith { category ->
                val index: Int = categories.indexOf(category)

                if(reversed)
                    (categories.size - 1 - index).toDouble()
                else
                    index.toDouble()
            }

            return categoryPositions
        }
    }
}
