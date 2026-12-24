package com.hartwig.hmftools.cup.vis.data

import org.junit.Assert.assertEquals
import org.junit.Test

class CancerTypeTest
{
    @Test
    fun firstSeparatorSplitsSupertypeAndSubtype()
    {
        assertEquals(
            CancerType("Anogenital", "Anogenital"),
            CancerType.fromString("Anogenital")
        )

        assertEquals(
            CancerType("Skin", "Melanoma"),
            CancerType.fromString("Skin: Melanoma"))

        assertEquals(
            CancerType("Lung", "Non-small cell: LUAD"),
            CancerType.fromString("Lung: Non-small cell: LUAD")
        )
    }
}
