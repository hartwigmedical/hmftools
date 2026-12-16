package com.hartwig.hmftools.qsee.vis.data

import com.hartwig.hmftools.qsee.common.QseeConstants.QC_LOGGER
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_NAME
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_TYPE
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_VALUE
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_SAMPLE_ID
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_SAMPLE_TYPE
import com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_SOURCE_TOOL
import com.hartwig.hmftools.qsee.common.SampleType
import com.hartwig.hmftools.qsee.feature.FeatureType
import com.hartwig.hmftools.qsee.vis.VisDataFile.COL_PLOT_METADATA
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.kotlinx.dataframe.DataFrame
import org.jetbrains.kotlinx.dataframe.api.ParserOptions
import org.jetbrains.kotlinx.dataframe.api.convert
import org.jetbrains.kotlinx.dataframe.api.filter
import org.jetbrains.kotlinx.dataframe.api.getValue
import org.jetbrains.kotlinx.dataframe.api.leftJoin
import org.jetbrains.kotlinx.dataframe.api.remove
import org.jetbrains.kotlinx.dataframe.api.select
import org.jetbrains.kotlinx.dataframe.api.toDataFrame
import org.jetbrains.kotlinx.dataframe.api.with
import org.jetbrains.kotlinx.dataframe.io.ColType
import org.jetbrains.kotlinx.dataframe.io.readTsv

object VisDataLoader
{
    private val PARSER_OPTIONS: ParserOptions = ParserOptions(nullStrings = setOf("NA", "null"))

    private val KEY_COLUMN_TYPES: Map<String, ColType> = mapOf(
        COL_SAMPLE_TYPE to ColType.String,
        COL_FEATURE_TYPE to ColType.String,
        COL_FEATURE_NAME to ColType.String,
    )

    private val COHORT_COLUMN_NAMES: List<String> = KEY_COLUMN_TYPES.keys.toList() + NamedPercentile.entries.map { it.columnName }

    fun load(visDataFile: String, cohortPercentilesFile: String?, sampleIds: Set<String>): AnyFrame
    {
        val sampleData: AnyFrame = loadSampleData(visDataFile, sampleIds)
        val cohortData: AnyFrame = loadCohortData(cohortPercentilesFile)

        val visData: AnyFrame = sampleData.leftJoin(cohortData, COL_SAMPLE_TYPE, COL_FEATURE_TYPE, COL_FEATURE_NAME)
        return visData
    }

    private fun loadSampleData(visDataFile: String, sampleIds: Set<String>): AnyFrame
    {
        QC_LOGGER.info("Loading sample features from: {}", visDataFile)

        val columnTypes: Map<String, ColType> = KEY_COLUMN_TYPES + mapOf(
            COL_SAMPLE_ID to ColType.String,
            COL_FEATURE_VALUE to ColType.Double,
            COL_PLOT_METADATA to ColType.String,
        )

        val allSampleData: AnyFrame = DataFrame.readTsv(
            visDataFile,
            colTypes = columnTypes,
            parserOptions = PARSER_OPTIONS
        )

        val selectedSampleData: AnyFrame = allSampleData
            .filter { row -> row.getValue(COL_SAMPLE_ID) in sampleIds }
            .remove(COL_SOURCE_TOOL)
            .convertKeyColumnsToEnums()

        return selectedSampleData
    }

    private fun loadCohortData(cohortPercentilesFile: String?): AnyFrame
    {
        if(cohortPercentilesFile == null)
        {
            QC_LOGGER.info("No cohort percentiles provided - skipping plotting cohort data")
            val emptyColumns: Map<String, List<Any?>> = COHORT_COLUMN_NAMES.associateWith { emptyList() }
            val emptyCohortData: AnyFrame = emptyColumns.toDataFrame()
            return emptyCohortData
        }

        QC_LOGGER.info("Loading cohort percentiles from: {}", cohortPercentilesFile)

        val columnTypes: Map<String, ColType> = KEY_COLUMN_TYPES + NamedPercentile.entries.associate { it.columnName to ColType.Double }

        val percentilesData: AnyFrame = DataFrame.readTsv(
            cohortPercentilesFile,
            colTypes = columnTypes,
            parserOptions = PARSER_OPTIONS
        )

        val selectedPercentilesData: AnyFrame = percentilesData
            .select(*COHORT_COLUMN_NAMES.toTypedArray())
            .convertKeyColumnsToEnums()

        return selectedPercentilesData
    }

    private fun AnyFrame.convertKeyColumnsToEnums(): AnyFrame
    {
        val convertedData: AnyFrame = this
            .convert(COL_SAMPLE_TYPE).with { SampleType.valueOf(it as String) }
            .convert(COL_FEATURE_TYPE).with { FeatureType.valueOf(it as String) }

        return convertedData
    }
}
