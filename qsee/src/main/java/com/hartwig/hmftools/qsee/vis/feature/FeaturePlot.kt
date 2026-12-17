package com.hartwig.hmftools.qsee.vis.feature

import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_TYPE
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_VALUE
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_SAMPLE_TYPE
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.letsPlot.Figure

interface FeaturePlot
{
    fun create(visData: AnyFrame): Figure

    fun validateColumns(plotData: AnyFrame, extraRequiredColumns: List<String>)
    {
        val missingColumns: List<String> = (COMMON_COLUMNS + extraRequiredColumns).filter { !plotData.containsColumn(it) }
        require(missingColumns.isEmpty()) {
            "Plot data is missing columns($missingColumns)"
        }
    }

    companion object
    {
        private val COMMON_COLUMNS: List<String> = listOf(COL_SAMPLE_TYPE, COL_FEATURE_TYPE, COL_FEATURE_VALUE)
    }
}
