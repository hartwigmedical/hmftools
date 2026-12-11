package com.hartwig.hmftools.qsee.vis.data

import com.hartwig.hmftools.qsee.common.MultiFieldStringBuilder.parseMultiFieldAsMap
import com.hartwig.hmftools.qsee.common.QseeConstants.QC_LOGGER
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_NAME
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_TYPE
import com.hartwig.hmftools.qsee.feature.FeatureType
import com.hartwig.hmftools.qsee.vis.VisDataFile.COL_PLOT_METADATA
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.kotlinx.dataframe.api.addAll
import org.jetbrains.kotlinx.dataframe.api.filter
import org.jetbrains.kotlinx.dataframe.api.getValue
import org.jetbrains.kotlinx.dataframe.api.remove
import org.jetbrains.kotlinx.dataframe.api.toDataFrame

fun AnyFrame.getPlotDataFor(featureType: FeatureType): AnyFrame
{
    QC_LOGGER.info("Plotting featureType({})", featureType)

    val featureTypeData: AnyFrame = filter { row ->
        row.getValue<String>(COL_FEATURE_TYPE) == featureType.name
    }

    val plotData: AnyFrame = featureTypeData
        .splitMultiFieldColumn(COL_FEATURE_NAME)
        .splitMultiFieldColumn(COL_PLOT_METADATA)

    return plotData
}

private fun AnyFrame.splitMultiFieldColumn(columnName: String): AnyFrame
{
    if(!containsColumn(columnName))
        return this

    val values: List<String?> = this[columnName].values().map { it as String? }

    if(values.all { it.isNullOrEmpty() })
        return this

    val parsedRows: List<Map<String, String>> = values.map { value -> parseMultiFieldAsMap(value) }

    val keyValueData: AnyFrame = remove(columnName).addAll(parsedRows.toDataFrame())
    return keyValueData
}

fun AnyFrame.hasCohortData(): Boolean
{
    if(!containsColumn(NamedPercentile.MID.columnName))
        return false

    val hasCohortData: Boolean = this[NamedPercentile.MID.columnName].values().any { it != null }
    return hasCohortData
}