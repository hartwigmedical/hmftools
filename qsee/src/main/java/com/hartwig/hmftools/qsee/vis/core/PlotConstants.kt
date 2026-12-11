package com.hartwig.hmftools.qsee.vis.core

import com.hartwig.hmftools.common.genome.region.Orientation
import com.hartwig.hmftools.qsee.common.SampleType
import com.hartwig.hmftools.qsee.status.QcStatusType
import org.jetbrains.letsPlot.intern.Feature
import org.jetbrains.letsPlot.intern.FeatureList
import org.jetbrains.letsPlot.themes.elementBlank
import org.jetbrains.letsPlot.themes.theme
import org.jetbrains.letsPlot.themes.themeBW

object PlotConstants
{
    val SAMPLE_TYPE_COLORS: Map<String, String> = mapOf(
        SampleType.TUMOR.name to "#D1392C",
        SampleType.NORMAL.name to "#4A7DB4",
    )

    val SAMPLE_TYPE_DISPLAY_NAMES: Map<String, String> = mapOf(
        SampleType.TUMOR.name to "Tumor",
        SampleType.NORMAL.name to "Normal",
    )

    val QC_STATUS_COLORS: Map<String, String> = mapOf(
        QcStatusType.FAIL.name to "#F3C27B",
        QcStatusType.WARN.name to "#FCFFC6",
        QcStatusType.PASS.name to "#FFFFFF00",
    )

    val READ_ORIENTATION_SHAPES: Map<String, Int> = mapOf(
        Orientation.FORWARD.name to 24,
        Orientation.REVERSE.name to 25,
    )

    val BASE_THEME: Feature = themeBW() + theme(panelGrid = elementBlank(), plotBackground = elementBlank()).legendPositionNone()

    // Adds nothing to a plot. Cleans up if statements, e.g. `plot += if(condition) layer else NO_COMPONENT`
    val NO_COMPONENT: Feature = FeatureList(emptyList())
}
