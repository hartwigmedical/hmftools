package com.hartwig.hmftools.qsee.vis.core

import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_VALUE
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_SAMPLE_TYPE
import com.hartwig.hmftools.qsee.vis.axis.GridLines
import com.hartwig.hmftools.qsee.vis.core.PlotConstants.BASE_THEME
import com.hartwig.hmftools.qsee.vis.core.PlotConstants.NO_COMPONENT
import com.hartwig.hmftools.qsee.vis.core.PlotConstants.SAMPLE_TYPE_COLORS
import com.hartwig.hmftools.qsee.vis.data.NamedPercentile
import com.hartwig.hmftools.qsee.vis.data.hasCohortData
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.kotlinx.dataframe.api.toMap
import org.jetbrains.letsPlot.geom.geomLineRange
import org.jetbrains.letsPlot.geom.geomPoint
import org.jetbrains.letsPlot.intern.Feature
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.intern.layer.PosOptions
import org.jetbrains.letsPlot.letsPlot
import org.jetbrains.letsPlot.pos.positionDodge
import org.jetbrains.letsPlot.scale.scaleColorManual
import org.jetbrains.letsPlot.scale.scaleFillManual

object PointRangePlot
{
    private val POSITION_DODGE: PosOptions by lazy { positionDodge(0.5) }
    private const val POINT_SHAPE: Int = 21
    private const val POINT_SIZE: Double = 0.735
    private const val RANGE_LINE_SIZE: Double = 0.3
    private const val RANGE_LINE_TYPE: String = "11"

    fun create(
        plotData: AnyFrame,
        xColumn: String,
        xGridLines: List<Double> = emptyList(),
        yGridLines: List<Double> = emptyList(),
    ): Plot
    {
        var plot: Plot = letsPlot(plotData.toMap()) { x = xColumn; y = COL_FEATURE_VALUE; fill = COL_SAMPLE_TYPE }

        plot += if(xGridLines.isNotEmpty()) GridLines.vertical(xGridLines) else NO_COMPONENT
        plot += if(yGridLines.isNotEmpty()) GridLines.horizontal(yGridLines) else NO_COMPONENT

        plot += if(plotData.hasCohortData()) cohortRanges() else NO_COMPONENT

        plot += geomPoint(position = POSITION_DODGE, shape = POINT_SHAPE, size = POINT_SIZE) { color = COL_SAMPLE_TYPE }
        plot += scaleFillManual(values = SAMPLE_TYPE_COLORS)
        plot += scaleColorManual(values = SAMPLE_TYPE_COLORS)

        return plot + BASE_THEME
    }

    private fun cohortRanges(): Feature
    {
        return geomLineRange(position = POSITION_DODGE, size = RANGE_LINE_SIZE, linetype = RANGE_LINE_TYPE) {
            ymin = NamedPercentile.MIN.columnName
            ymax = NamedPercentile.MAX.columnName
            color = COL_SAMPLE_TYPE
        }
    }
}
