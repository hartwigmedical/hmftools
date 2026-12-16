package com.hartwig.hmftools.qsee.vis.core

import com.hartwig.hmftools.qsee.vis.PlotConstants.COHORT_ALPHA
import com.hartwig.hmftools.qsee.vis.PlotConstants.QC_STATUS_COLORS
import com.hartwig.hmftools.qsee.vis.PlotConstants.READ_ORIENTATION_SHAPES
import com.hartwig.hmftools.qsee.vis.PlotConstants.KEY_SIZE_READ_STRAND
import com.hartwig.hmftools.qsee.vis.PlotConstants.SAMPLE_TYPE_COLORS
import com.hartwig.hmftools.qsee.vis.PlotConstants.SAMPLE_TYPE_DISPLAY_NAMES
import com.hartwig.hmftools.qsee.vis.PlotConstants.KEY_SIZE_SAMPLE_TYPE
import com.hartwig.hmftools.qsee.vis.PlotConstants.TEXT_THEME
import org.jetbrains.letsPlot.geom.geomPoint
import org.jetbrains.letsPlot.geom.geomTile
import org.jetbrains.letsPlot.intern.Feature
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.letsPlot
import org.jetbrains.letsPlot.scale.layerKey
import org.jetbrains.letsPlot.themes.elementBlank
import org.jetbrains.letsPlot.themes.elementText
import org.jetbrains.letsPlot.themes.theme
import org.jetbrains.letsPlot.themes.themeVoid

object LegendPlot
{
    private const val SAMPLE_TYPE_TITLE: String = "Sample type"
    private const val READ_STRAND_TITLE: String = "Read strand"
    private const val QC_STATUS_TITLE: String = "QC status"

    private const val SAMPLE_TYPE_SHAPE: Int = 22
    private const val READ_STRAND_FILL: String = "grey50"
    private const val KEY_BORDER_COLOR: String = "black"
    private const val KEY_BORDER_WIDTH: Double = 0.5

    private const val SAMPLE_ALPHA: Double = 1.0

    private val LEGEND_THEME: Feature = themeVoid() + TEXT_THEME + theme(
        axisText = elementText(angle = 0),
        axisTextX = elementBlank(),
        axisTextY = elementBlank(),
        axisTitle = elementBlank(),
        plotBackground = elementBlank(),
        legendKeySize = 30,
        legendKeySpacingY = 6,
        legendSpacingY = 30
    )
        .legendPosition(0.0, 0.5)
        .legendJustification(0.0, 0.5)

    fun create(showQcStatus: Boolean): Plot
    {
        var plot: Plot = letsPlot()

        for((sampleType, sampleTypeColor) in SAMPLE_TYPE_COLORS)
        {
            val displayName: String = SAMPLE_TYPE_DISPLAY_NAMES.getValue(sampleType)

            val sampleKey: Map<String, Any> = layerKey(
                label = "$displayName sample",
                group = SAMPLE_TYPE_TITLE,
                fill = sampleTypeColor,
                color = KEY_BORDER_COLOR,
                stroke = KEY_BORDER_WIDTH,
                shape = SAMPLE_TYPE_SHAPE,
                size = KEY_SIZE_SAMPLE_TYPE,
                alpha = SAMPLE_ALPHA
            )

            val cohortKey: Map<String, Any> = layerKey(
                label = "$displayName cohort",
                group = SAMPLE_TYPE_TITLE,
                fill = sampleTypeColor,
                color = KEY_BORDER_COLOR,
                stroke = KEY_BORDER_WIDTH,
                shape = SAMPLE_TYPE_SHAPE,
                size = KEY_SIZE_SAMPLE_TYPE,
                alpha = COHORT_ALPHA
            )

            plot += geomPoint(x = 0, y = 0, alpha = 0, manualKey = sampleKey)
            plot += geomPoint(x = 0, y = 0, alpha = 0, manualKey = cohortKey)
        }

        for((orientationName, readStrandShape) in READ_ORIENTATION_SHAPES)
        {
            val readStrandLabel: String = orientationName.lowercase().replaceFirstChar { it.uppercase() }

            val readStrandKey: Map<String, Any> = layerKey(
                label = readStrandLabel,
                group = READ_STRAND_TITLE,
                shape = readStrandShape,
                fill = READ_STRAND_FILL,
                color = KEY_BORDER_COLOR,
                size = KEY_SIZE_READ_STRAND,
                stroke = KEY_BORDER_WIDTH,
                alpha = SAMPLE_ALPHA
            )

            plot += geomPoint(x = 0, y = 0, alpha = 0, manualKey = readStrandKey)
        }

        if(showQcStatus)
        {
            for((qcStatus, qcStatusColor) in QC_STATUS_COLORS)
            {
                val qcStatusKey: Map<String, Any> = layerKey(
                    label = qcStatus.name,
                    group = QC_STATUS_TITLE,
                    fill = qcStatusColor,
                    color = KEY_BORDER_COLOR,
                    size = KEY_BORDER_WIDTH,
                    alpha = SAMPLE_ALPHA
                )

                plot += geomTile(x = 0, y = 0, alpha = 0, manualKey = qcStatusKey)
            }
        }

        plot += LEGEND_THEME

        return plot
    }
}
