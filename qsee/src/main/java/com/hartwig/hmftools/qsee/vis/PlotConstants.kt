package com.hartwig.hmftools.qsee.vis

import com.hartwig.hmftools.common.genome.region.Orientation
import com.hartwig.hmftools.qsee.common.SampleType
import com.hartwig.hmftools.qsee.status.QcStatusType
import org.jetbrains.letsPlot.intern.Feature
import org.jetbrains.letsPlot.intern.FeatureList
import org.jetbrains.letsPlot.intern.layer.PosOptions
import org.jetbrains.letsPlot.pos.positionDodge
import org.jetbrains.letsPlot.themes.elementBlank
import org.jetbrains.letsPlot.themes.elementLine
import org.jetbrains.letsPlot.themes.elementRect
import org.jetbrains.letsPlot.themes.elementText
import org.jetbrains.letsPlot.themes.theme
import org.jetbrains.letsPlot.themes.themeBW

object PlotConstants
{
    val SAMPLE_TYPE_COLORS: Map<SampleType, String> = mapOf(
        SampleType.TUMOR to "#D1392C",
        SampleType.NORMAL to "#4A7DB4",
    )

    val SAMPLE_TYPE_DISPLAY_NAMES: Map<SampleType, String> = mapOf(
        SampleType.TUMOR to "Tumor",
        SampleType.NORMAL to "Normal",
    )

    val QC_STATUS_COLORS: Map<QcStatusType, String> = mapOf(
        QcStatusType.FAIL to "#F3C27B",
        QcStatusType.WARN to "#FCFFC6",
        QcStatusType.PASS to "#FFFFFF00",
    )

    val READ_ORIENTATION_SHAPES: Map<String, Int> = mapOf(
        Orientation.FORWARD.name to 24,
        Orientation.REVERSE.name to 25,
    )

    val POSITION_DODGE: PosOptions by lazy { positionDodge(0.5) }
    const val POINT_SHAPE: Int = 21
    const val POINT_SIZE_BOX_PLOT: Double = 5.0
    const val POINT_SIZE_POINT_RANGE: Double = 2.5
    const val POINT_STROKE: Double = 1.0
    const val KEY_SIZE_SAMPLE_TYPE: Double = 12.0
    const val KEY_SIZE_READ_STRAND: Double = 8.0
    const val COHORT_ALPHA: Double = 0.2

    const val COLOR_BOX_OUTLINE: String = "#B3B3B3"
    const val COLOR_GRID_LINE: String = "#EEEEEE"
    const val COLOR_ANNOTATION_TEXT: String = "#666666"
    const val GRID_LINE_SIZE: Double = 1.0

    val BASE_TEXT: Map<String, Any> = elementText(size = 22, color = "black")

    val TEXT_THEME: Feature = theme(
        text = BASE_TEXT,
        title = elementText(size = 26),
        axisTitle = elementText(size = 26),
        legendTitle = elementText(size = 26),
        plotTitle = elementText(size = 28),
        plotSubtitle = elementText(size = 22),
    )

    val BASE_THEME: Feature = themeBW() + TEXT_THEME + theme(
        panelGrid = elementBlank(),
        plotBackground = elementBlank(),
        line = elementLine(size = 1.5),
        rect = elementRect(size = 1.5),
        axisText = elementText(angle = 0),  // If axis text angle not defined, lets-plot will auto-rotate crowded text
        axisTicksLength = 8,
        plotTitle = elementText(margin = listOf(0, 0, 10, 0)),
        plotSubtitle = elementText(margin = listOf(0, 0, 10, 0))
    ).legendPositionNone()

    // Adds nothing to a plot. Cleans up if statements, e.g. `plot += if(condition) layer else NO_COMPONENT`
    val NO_COMPONENT: Feature = FeatureList(emptyList())
}
