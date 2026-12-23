package com.hartwig.hmftools.cup.vis.heatmap

import org.junit.Assert.assertEquals
import org.junit.Test

class HeatmapDividersTest
{
    @Test
    fun dividerBetweenSupertypes()
    {
        val categoryPositions: Map<String, Double> = mapOf(
            "Anogenital" to 0.0,
            "Breast: Other" to 1.0,
            "Breast: TNBC" to 2.0,
        )

        val dividers: List<Double> = HeatmapDividers.positions(categoryPositions, toGroup = { it.substringBefore(": ") })

        assertEquals(listOf(0.5), dividers)
    }
}
