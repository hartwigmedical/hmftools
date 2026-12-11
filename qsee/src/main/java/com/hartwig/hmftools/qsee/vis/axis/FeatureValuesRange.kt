package com.hartwig.hmftools.qsee.vis.axis

import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_VALUE
import com.hartwig.hmftools.qsee.vis.data.NamedPercentile
import org.jetbrains.kotlinx.dataframe.AnyFrame

object FeatureValuesRange
{
    fun fromPlotData(plotData: AnyFrame): Pair<Double, Double>
    {
        val allValues: List<Any?> =
                plotData[COL_FEATURE_VALUE].values() +
                plotData[NamedPercentile.MIN.columnName].values() +
                plotData[NamedPercentile.MAX.columnName].values()

        val values: List<Double> = allValues.map { it as Double? }.filterNotNull()

        val range: Pair<Double, Double> = Pair(values.min(), values.max())
        return range
    }
}
