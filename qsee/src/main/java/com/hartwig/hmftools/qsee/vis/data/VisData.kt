package com.hartwig.hmftools.qsee.vis.data

import com.hartwig.hmftools.qsee.common.MultiFieldStringBuilder.FIELD_KEY_VALUE_SEPARATOR
import com.hartwig.hmftools.qsee.common.MultiFieldStringBuilder.parseMultiFieldAsMap
import com.hartwig.hmftools.qsee.common.QseeConstants.QC_LOGGER
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_NAME
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_TYPE
import com.hartwig.hmftools.qsee.feature.FeatureMetadata.FIELD_NUMBER_FORMAT
import com.hartwig.hmftools.qsee.feature.FeatureMetadata.FIELD_QC_STATUS
import com.hartwig.hmftools.qsee.feature.FeatureType
import com.hartwig.hmftools.qsee.feature.NumberFormat
import com.hartwig.hmftools.qsee.status.QcStatusType
import com.hartwig.hmftools.qsee.vis.VisDataFile.COL_PLOT_METADATA
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.kotlinx.dataframe.api.addAll
import org.jetbrains.kotlinx.dataframe.api.convert
import org.jetbrains.kotlinx.dataframe.api.filter
import org.jetbrains.kotlinx.dataframe.api.getValue
import org.jetbrains.kotlinx.dataframe.api.remove
import org.jetbrains.kotlinx.dataframe.api.toDataFrame
import org.jetbrains.kotlinx.dataframe.api.with

fun AnyFrame.getPlotDataFor(featureType: FeatureType): AnyFrame
{
    QC_LOGGER.info("Plotting featureType({})", featureType)

    val featureTypeData: AnyFrame = filter { row ->
        row.getValue<FeatureType>(COL_FEATURE_TYPE) == featureType
    }

    val plotData: AnyFrame = featureTypeData
        .splitMultiFieldColumn(COL_FEATURE_NAME)
        .splitMultiFieldColumn(COL_PLOT_METADATA)
        .convertMetadataColumnsToEnums()

    return plotData
}

private fun AnyFrame.splitMultiFieldColumn(columnName: String): AnyFrame
{
    if(!containsColumn(columnName))
        return this

    val values: List<String?> = this[columnName].values().map { it as String? }

    val isMultiFieldColumn: Boolean = values.filterNotNull().any { it.contains(FIELD_KEY_VALUE_SEPARATOR) }
    if(!isMultiFieldColumn)
        return this

    val parsedRows: List<Map<String, String>> = values.map { value -> parseMultiFieldAsMap(value) }

    val keyValueData: AnyFrame = remove(columnName).addAll(parsedRows.toDataFrame())
    return keyValueData
}

private fun AnyFrame.convertMetadataColumnsToEnums(): AnyFrame
{
    var convertedData: AnyFrame = this

    if(containsColumn(FIELD_NUMBER_FORMAT))
    {
        convertedData = convertedData
            .convert(FIELD_NUMBER_FORMAT)
            .with { NumberFormat.fromDisplayString(it as String?) }
    }

    if(containsColumn(FIELD_QC_STATUS))
    {
        convertedData = convertedData
            .convert(FIELD_QC_STATUS)
            .with { QcStatusType.fromDisplayString(it as String?) }
    }

    return convertedData
}

fun AnyFrame.hasCohortData(): Boolean
{
    if(!containsColumn(NamedPercentile.MID.columnName))
        return false
    else
        return this[NamedPercentile.MID.columnName].values().any { it != null }
}