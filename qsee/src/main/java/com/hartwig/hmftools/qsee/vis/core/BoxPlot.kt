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
import org.jetbrains.letsPlot.Stat
import org.jetbrains.letsPlot.geom.geomBoxplot
import org.jetbrains.letsPlot.geom.geomPoint
import org.jetbrains.letsPlot.intern.Feature
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.intern.layer.PosOptions
import org.jetbrains.letsPlot.letsPlot
import org.jetbrains.letsPlot.pos.positionDodge
import org.jetbrains.letsPlot.scale.scaleFillManual

object BoxPlot
{
    private val POSITION_DODGE: PosOptions by lazy { positionDodge(0.5) }
    private const val BOX_WIDTH: Double = 0.4
    private const val BOX_ALPHA: Double = 0.3
    private const val BOX_COLOR: String = "#B3B3B3"
    private const val POINT_SHAPE: Int = 21
    private const val POINT_SIZE: Double = 1.575

    fun create(
        plotData: AnyFrame,
        xColumn: String,
        xGridLines: List<Double> = emptyList(),
        yGridLines: List<Double> = emptyList(),
        pointShapeColumn: String? = null,
    ): Plot
    {
        var plot: Plot = letsPlot(plotData.toMap()) {
            x = xColumn
            y = COL_FEATURE_VALUE
            fill = COL_SAMPLE_TYPE
            group = pointShapeColumn
        }

        plot += if(xGridLines.isNotEmpty()) GridLines.vertical(xGridLines) else NO_COMPONENT
        plot += if(yGridLines.isNotEmpty()) GridLines.horizontal(yGridLines) else NO_COMPONENT

        plot += if(plotData.hasCohortData()) cohortBoxes() else NO_COMPONENT
        plot += if(pointShapeColumn == null) samplePoints() else samplePointsWithCustomShapes(pointShapeColumn)

        plot += scaleFillManual(values = SAMPLE_TYPE_COLORS)

        return plot + BASE_THEME
    }

    private fun samplePoints(): geomPoint
    {
        return geomPoint(size = POINT_SIZE, position = POSITION_DODGE, shape = POINT_SHAPE)
    }

    private fun samplePointsWithCustomShapes(pointShapeColumn: String?): geomPoint
    {
        return geomPoint(size = POINT_SIZE, position = POSITION_DODGE) { shape = pointShapeColumn }
    }

    private fun cohortBoxes(): Feature
    {
        return geomBoxplot(
            stat = Stat.identity,
            position = POSITION_DODGE,
            width = BOX_WIDTH,
            alpha = BOX_ALPHA,
            color = BOX_COLOR
        ) {
            ymin = NamedPercentile.MIN.columnName
            lower = NamedPercentile.LOWER.columnName
            middle = NamedPercentile.MID.columnName
            upper = NamedPercentile.UPPER.columnName
            ymax = NamedPercentile.MAX.columnName
        }
    }
}
