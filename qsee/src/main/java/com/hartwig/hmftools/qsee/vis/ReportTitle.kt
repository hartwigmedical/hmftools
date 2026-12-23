package com.hartwig.hmftools.qsee.vis

import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_SAMPLE_TYPE
import com.hartwig.hmftools.qsee.common.SampleType
import com.hartwig.hmftools.qsee.feature.FeatureMetadata.FIELD_DISPLAY_NAME
import com.hartwig.hmftools.qsee.feature.FeatureMetadata.FIELD_QC_STATUS
import com.hartwig.hmftools.qsee.feature.FeatureMetadata.FIELD_QC_THRESHOLD
import com.hartwig.hmftools.qsee.feature.FeatureType
import com.hartwig.hmftools.qsee.status.QcStatusType
import com.hartwig.hmftools.qsee.vis.PlotConstants.SAMPLE_TYPE_DISPLAY_NAMES
import com.hartwig.hmftools.qsee.vis.PlotConstants.BASE_TEXT
import com.hartwig.hmftools.qsee.vis.data.getPlotDataFor
import com.hartwig.hmftools.common.plot.canvas.CanvasCell
import com.hartwig.hmftools.common.plot.canvas.Side
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.kotlinx.dataframe.AnyRow
import org.jetbrains.kotlinx.dataframe.api.getValue
import org.jetbrains.kotlinx.dataframe.api.rows
import org.jetbrains.letsPlot.themes.elementText

object ReportTitle
{
    private val FLAGGED_QC_STATUSES: List<QcStatusType> = listOf(QcStatusType.FAIL, QcStatusType.WARN)

    private const val TITLE_TEXT_SIZE: Double = 36.0
    private const val SUBTITLE_TEXT_SIZE: Double = 22.0
    private const val TITLE_MARGIN_BOTTOM: Int = 20

    private val SUBTITLE_TEXT: Map<String, Any> = BASE_TEXT + elementText(
        size = SUBTITLE_TEXT_SIZE,
        margin = listOf(4, 0, TITLE_MARGIN_BOTTOM, 20)
    )

    fun add(cell: CanvasCell, tumorId: String, visData: AnyFrame): CanvasCell
    {
        val summaryTableData: AnyFrame = visData.getPlotDataFor(FeatureType.SUMMARY_TABLE)
        val flaggedFeatures: List<FlaggedFeature> = getFlaggedFeatures(summaryTableData)

        val title: String = formTitle(tumorId, flaggedFeatures)
        val subtitle: String? = formSubtitle(flaggedFeatures)

        val titleMarginBottom: Int = if(subtitle == null) TITLE_MARGIN_BOTTOM else 0

        val titleText: Map<String, Any> = BASE_TEXT + elementText(
            size = TITLE_TEXT_SIZE,
            face = "bold",
            margin = listOf(15, 0, titleMarginBottom, 20)
        )

        var titledCell: CanvasCell = cell

        if(subtitle != null)
            titledCell = titledCell.annotate(Side.TOP, subtitle, SUBTITLE_TEXT)

        titledCell = titledCell.annotate(Side.TOP, title, titleText)

        return titledCell
    }

    fun formTitle(tumorId: String, flaggedFeatures: List<FlaggedFeature>): String
    {
        val worstQcStatus: QcStatusType = when
        {
            flaggedFeatures.any { it.qcStatus == QcStatusType.FAIL } -> QcStatusType.FAIL
            flaggedFeatures.any { it.qcStatus == QcStatusType.WARN } -> QcStatusType.WARN
            else -> QcStatusType.PASS
        }

        val title = "$tumorId: $worstQcStatus"
        return title
    }

    fun formSubtitle(flaggedFeatures: List<FlaggedFeature>): String?
    {
        val sampleTypeLines: MutableList<String> = mutableListOf()

        for((sampleType, sampleTypeDisplayName) in SAMPLE_TYPE_DISPLAY_NAMES)
        {
            val lineParts: MutableList<String> = mutableListOf(sampleTypeDisplayName)

            for(qcStatus in FLAGGED_QC_STATUSES)
            {
                val featureLabels: List<String> = flaggedFeatures
                    .filter { it.sampleType == sampleType && it.qcStatus == qcStatus }
                    .map { it.label }

                if(featureLabels.isEmpty())
                    continue

                val featureLabelsString: String = featureLabels.joinToString(", ")
                lineParts.add("$qcStatus: $featureLabelsString")
            }

            val hasFlaggedFeatures: Boolean = lineParts.size > 1
            if(hasFlaggedFeatures)
            {
                val line: String = lineParts.joinToString(" - ")
                sampleTypeLines.add(line)
            }
        }

        if(sampleTypeLines.isEmpty())
            return null

        val subtitle: String = sampleTypeLines.joinToString("\n")
        return subtitle
    }

    private fun getFlaggedFeatures(summaryTableData: AnyFrame): List<FlaggedFeature>
    {
        val flaggedFeatures: MutableList<FlaggedFeature> = mutableListOf()

        for(row: AnyRow in summaryTableData.rows())
        {
            val qcStatus: QcStatusType = row.getValue(FIELD_QC_STATUS)
            if(qcStatus !in FLAGGED_QC_STATUSES)
                continue

            val sampleType: SampleType = row.getValue(COL_SAMPLE_TYPE)
            val displayName: String = row.getValue(FIELD_DISPLAY_NAME)
            val qcThreshold: String = row.getValue(FIELD_QC_THRESHOLD)

            val flaggedFeature = FlaggedFeature(sampleType, qcStatus, "$displayName ($qcThreshold)")
            flaggedFeatures.add(flaggedFeature)
        }

        return flaggedFeatures
    }
}

data class FlaggedFeature(val sampleType: SampleType, val qcStatus: QcStatusType, val label: String)
