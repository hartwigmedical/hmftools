package com.hartwig.hmftools.qsee.vis.data

import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_NAME
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_VALUE
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_SAMPLE_ID
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_SAMPLE_TYPE
import com.hartwig.hmftools.qsee.common.SampleType
import com.hartwig.hmftools.qsee.feature.FeatureMetadata.FIELD_DISPLAY_NAME
import com.hartwig.hmftools.qsee.feature.FeatureMetadata.FIELD_NUMBER_FORMAT
import com.hartwig.hmftools.qsee.feature.FeatureMetadata.FIELD_QC_STATUS
import com.hartwig.hmftools.qsee.feature.FeatureType
import com.hartwig.hmftools.qsee.feature.NumberFormat
import com.hartwig.hmftools.qsee.status.QcStatusType
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.kotlinx.dataframe.api.rows
import org.jetbrains.kotlinx.dataframe.api.select
import org.jetbrains.kotlinx.dataframe.api.toMap
import org.junit.Assert.assertEquals
import org.junit.Test
import java.io.File
import java.net.URL

class VisDataTest
{
    private val visData: AnyFrame = VisDataLoader.load(
        visDataFile = resourcePath("/vis_data/dummy.qsee.vis.data.tsv"),
        cohortPercentilesFile = resourcePath("/vis_data/dummy.qsee.cohort.percentiles.tsv"),
        sampleIds = setOf(TUMOR_ID, NORMAL_ID)
    )

    @Test
    fun selectedSamplesHaveCohortPercentilesAndParsedMetadata()
    {
        val plotData: AnyFrame = visData.getPlotDataFor(FeatureType.SUMMARY_TABLE)

        val selectedData: AnyFrame = plotData.select(
            COL_SAMPLE_ID,
            COL_SAMPLE_TYPE,
            COL_FEATURE_NAME,
            COL_FEATURE_VALUE,
            FIELD_QC_STATUS,
            FIELD_NUMBER_FORMAT,
            MID_PERCENTILE
        )

        val actualRows: List<Map<String, Any?>> = selectedData.rows().map { it.toMap() }

        val expectedRows: List<Map<String, Any?>> = listOf(
            mapOf(
                COL_SAMPLE_ID to TUMOR_ID,
                COL_SAMPLE_TYPE to SampleType.TUMOR,
                COL_FEATURE_NAME to "MEAN_COVERAGE",
                COL_FEATURE_VALUE to 100.0,
                FIELD_QC_STATUS to QcStatusType.PASS,
                FIELD_NUMBER_FORMAT to NumberFormat.NUMBER,
                MID_PERCENTILE to 90.0
            ),
            mapOf(
                COL_SAMPLE_ID to NORMAL_ID,
                COL_SAMPLE_TYPE to SampleType.NORMAL,
                COL_FEATURE_NAME to "MEAN_COVERAGE",
                COL_FEATURE_VALUE to 30.0,
                FIELD_QC_STATUS to QcStatusType.WARN,
                FIELD_NUMBER_FORMAT to NumberFormat.NUMBER,
                MID_PERCENTILE to null
            ),
        )

        assertEquals(expectedRows, actualRows)
    }

    @Test
    fun multiFieldFeatureNameIsSplitIntoColumns()
    {
        val plotData: AnyFrame = visData.getPlotDataFor(FeatureType.DISCORDANT_FRAG_FREQ)

        val selectedData: AnyFrame = plotData.select(
            COL_SAMPLE_ID,
            FIELD_FRAG_TYPE,
            COL_FEATURE_VALUE,
            FIELD_DISPLAY_NAME
        )

        val actualRows: List<Map<String, Any?>> = selectedData.rows().map { it.toMap() }

        val expectedRows: List<Map<String, Any?>> = listOf(
            mapOf(
                COL_SAMPLE_ID to TUMOR_ID,
                FIELD_FRAG_TYPE to "DEL_DUP_SHORT",
                COL_FEATURE_VALUE to 0.2,
                FIELD_DISPLAY_NAME to "Del/Dup 1K-5K"
            ),
        )

        assertEquals(expectedRows, actualRows)
    }

    companion object
    {
        private const val TUMOR_ID: String = "TUMOR_ID"
        private const val NORMAL_ID: String = "NORMAL_ID"

        private const val FIELD_FRAG_TYPE: String = "DiscordantFragType"
        private val MID_PERCENTILE: String = NamedPercentile.MID.columnName

        private fun resourcePath(resource: String): String
        {
            val resourceUrl: URL = VisDataTest::class.java.getResource(resource)!!
            val resourceFile = File(resourceUrl.toURI())
            return resourceFile.absolutePath
        }
    }
}
