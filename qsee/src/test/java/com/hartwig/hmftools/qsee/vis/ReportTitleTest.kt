package com.hartwig.hmftools.qsee.vis

import com.hartwig.hmftools.qsee.common.SampleType
import com.hartwig.hmftools.qsee.status.QcStatusType
import org.junit.Assert.assertEquals
import org.junit.Test

class ReportTitleTest
{
    private val tumorFail1: FlaggedFeature = FlaggedFeature(SampleType.TUMOR, QcStatusType.FAIL, "Feature 1 (>1)")
    private val tumorFail2: FlaggedFeature = FlaggedFeature(SampleType.TUMOR, QcStatusType.FAIL, "Feature 2 (>2)")
    private val tumorWarn3: FlaggedFeature = FlaggedFeature(SampleType.TUMOR, QcStatusType.WARN, "Feature 3 (>3)")
    private val normalWarn4: FlaggedFeature = FlaggedFeature(SampleType.NORMAL, QcStatusType.WARN, "Feature 4 (>4)")

    @Test
    fun titleShowsWorstQcStatus()
    {
        val actualTitles: List<String> = listOf(
            ReportTitle.formTitle("SAMPLE_ID", emptyList()),
            ReportTitle.formTitle("SAMPLE_ID", listOf(normalWarn4)),
            ReportTitle.formTitle("SAMPLE_ID", listOf(normalWarn4, tumorFail1)),
        )

        val expectedTitles: List<String> = listOf(
            "SAMPLE_ID: PASS",
            "SAMPLE_ID: WARN",
            "SAMPLE_ID: FAIL",
        )

        assertEquals(expectedTitles, actualTitles)
    }

    @Test
    fun subtitleListsFlaggedFeaturesPerSampleType()
    {
        val actualSubtitles: List<String?> = listOf(
            ReportTitle.formSubtitle(emptyList()),
            ReportTitle.formSubtitle(listOf(tumorWarn3, tumorFail1, tumorFail2)),
            ReportTitle.formSubtitle(listOf(normalWarn4, tumorFail1)),
        )

        val expectedSubtitles: List<String?> = listOf(
            null,
            "Tumor - FAIL: Feature 1 (>1), Feature 2 (>2) - WARN: Feature 3 (>3)",
            "Tumor - FAIL: Feature 1 (>1)\nNormal - WARN: Feature 4 (>4)",
        )

        assertEquals(expectedSubtitles, actualSubtitles)
    }
}
