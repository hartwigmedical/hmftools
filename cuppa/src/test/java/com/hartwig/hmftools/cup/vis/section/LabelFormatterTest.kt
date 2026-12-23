package com.hartwig.hmftools.cup.vis.section

import org.junit.Assert.assertEquals
import org.junit.Test

class LabelFormatterTest
{
    @Test
    fun wrapBreaksAfterSpaceOrSlash()
    {
        val width: Int = 20

        val textToExpectedWrap: Map<String, String> = mapOf(
            "Bone/Soft tissue: Cartilaginous neoplasm" to "Bone/Soft tissue:\nCartilaginous\nneoplasm",
            "Gynecologic: Ovary/Fallopian tube" to "Gynecologic: Ovary/\nFallopian tube",
            "Pheochromocytomaparaganglioma" to "Pheochromocytomaparaganglioma",
        )

        for((text, expectedWrap) in textToExpectedWrap)
        {
            assertEquals(text, expectedWrap, LabelFormatter.wrap(text, width))
        }
    }
}
