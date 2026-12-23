package com.hartwig.hmftools.qsee.vis.core

import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_VALUE
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_SAMPLE_TYPE
import com.hartwig.hmftools.qsee.vis.PlotConstants.BASE_THEME
import com.hartwig.hmftools.qsee.vis.PlotConstants.COLOR_BOX_OUTLINE
import com.hartwig.hmftools.qsee.vis.PlotConstants.POINT_SIZE_BOX_PLOT
import com.hartwig.hmftools.qsee.vis.PlotConstants.COHORT_ALPHA
import com.hartwig.hmftools.qsee.vis.PlotConstants.NO_COMPONENT
import com.hartwig.hmftools.qsee.vis.PlotConstants.POINT_SHAPE
import com.hartwig.hmftools.qsee.vis.PlotConstants.POINT_STROKE
import com.hartwig.hmftools.qsee.vis.PlotConstants.POSITION_DODGE
import com.hartwig.hmftools.qsee.vis.PlotConstants.SAMPLE_TYPE_COLORS
import com.hartwig.hmftools.qsee.vis.data.NamedPercentile
import com.hartwig.hmftools.qsee.vis.data.hasCohortData
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.kotlinx.dataframe.api.toMap
import org.jetbrains.letsPlot.Stat
import org.jetbrains.letsPlot.geom.geomBoxplot
import org.jetbrains.letsPlot.geom.geomPoint
import org.jetbrains.letsPlot.intern.Feature
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.letsPlot
import org.jetbrains.letsPlot.scale.scaleFillManual

object BoxPlot
{
    const val BOX_WIDTH: Double = 0.4

    fun create(
        plotData: AnyFrame,
        xColumn: String,
        xGridLines: List<Double> = emptyList(),
        yGridLines: List<Double> = emptyList(),
        pointShapeColumn: String? = null,
        boxWidth: Double = BOX_WIDTH,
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

        plot += if(plotData.hasCohortData()) cohortBoxes(boxWidth) else NO_COMPONENT
        plot += if(pointShapeColumn == null) samplePoints() else samplePointsWithCustomShapes(pointShapeColumn)

        plot += scaleFillManual(values = SAMPLE_TYPE_COLORS)

        return plot + BASE_THEME
    }

    private fun samplePoints(): geomPoint
    {
        return geomPoint(size = POINT_SIZE_BOX_PLOT, stroke = POINT_STROKE, position = POSITION_DODGE, shape = POINT_SHAPE)
    }

    private fun samplePointsWithCustomShapes(pointShapeColumn: String?): geomPoint
    {
        return geomPoint(size = POINT_SIZE_BOX_PLOT, stroke = POINT_STROKE, position = POSITION_DODGE) { shape = pointShapeColumn }
    }

    private fun cohortBoxes(boxWidth: Double): Feature
    {
        return geomBoxplot(
            stat = Stat.identity,
            position = POSITION_DODGE,
            width = boxWidth,
            alpha = COHORT_ALPHA,
            color = COLOR_BOX_OUTLINE
        ) {
            ymin = NamedPercentile.MIN.columnName
            lower = NamedPercentile.LOWER.columnName
            middle = NamedPercentile.MID.columnName
            upper = NamedPercentile.UPPER.columnName
            ymax = NamedPercentile.MAX.columnName
        }
    }
}
