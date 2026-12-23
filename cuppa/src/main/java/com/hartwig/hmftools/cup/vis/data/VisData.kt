package com.hartwig.hmftools.cup.vis.data

import com.hartwig.hmftools.cup.common.CupConstants.CUP_LOGGER
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.kotlinx.dataframe.DataFrame
import org.jetbrains.kotlinx.dataframe.api.ParserOptions
import org.jetbrains.kotlinx.dataframe.api.rows
import org.jetbrains.kotlinx.dataframe.io.ColType
import org.jetbrains.kotlinx.dataframe.io.readTsv

data class VisDataRow(
    val sampleId: String?,
    val dataType: DataType,
    val classifierGroup: ClassifierGroup?,
    val classifierName: ClassifierName?,
    val featureName: String?,
    val featureValue: Double?,
    val cancerType: String,
    val dataValue: Double?,
    val rank: Int,
    val rankGroup: Int
)

object VisDataLoader
{
    private const val COL_SAMPLE_ID: String = "sample_id"
    private const val COL_DATA_TYPE: String = "data_type"
    private const val COL_CLASSIFIER_GROUP: String = "clf_group"
    private const val COL_CLASSIFIER_NAME: String = "clf_name"
    private const val COL_FEATURE_NAME: String = "feat_name"
    private const val COL_FEATURE_VALUE: String = "feat_value"
    private const val COL_CANCER_TYPE: String = "cancer_type"
    private const val COL_DATA_VALUE: String = "data_value"
    private const val COL_RANK: String = "rank"
    private const val COL_RANK_GROUP: String = "rank_group"

    private val PARSER_OPTIONS: ParserOptions = ParserOptions(nullStrings = setOf("", "NA", "nan"))

    private val COLUMN_TYPES: Map<String, ColType> = mapOf(
        COL_SAMPLE_ID to ColType.String,
        COL_DATA_TYPE to ColType.String,
        COL_CLASSIFIER_GROUP to ColType.String,
        COL_CLASSIFIER_NAME to ColType.String,
        COL_FEATURE_NAME to ColType.String,
        COL_FEATURE_VALUE to ColType.Double,
        COL_CANCER_TYPE to ColType.String,
        COL_DATA_VALUE to ColType.Double,
        COL_RANK to ColType.Int,
        COL_RANK_GROUP to ColType.Int,
    )

    fun load(visDataFile: String): List<VisDataRow>
    {
        CUP_LOGGER.info("Loading vis data from: {}", visDataFile)

        val visDataFrame: AnyFrame = DataFrame.readTsv(
            visDataFile,
            colTypes = COLUMN_TYPES,
            parserOptions = PARSER_OPTIONS
        )

        val visDataRows: List<VisDataRow> = visDataFrame.rows().map { row ->
            VisDataRow(
                sampleId = row[COL_SAMPLE_ID] as String?,
                dataType = DataType.fromString(row[COL_DATA_TYPE] as String),
                classifierGroup = (row[COL_CLASSIFIER_GROUP] as String?)?.let(ClassifierGroup::fromString),
                classifierName = (row[COL_CLASSIFIER_NAME] as String?)?.let(ClassifierName::fromString),
                featureName = row[COL_FEATURE_NAME] as String?,
                featureValue = row[COL_FEATURE_VALUE] as Double?,
                cancerType = row[COL_CANCER_TYPE] as String,
                dataValue = row[COL_DATA_VALUE] as Double?,
                rank = row[COL_RANK] as Int,
                rankGroup = row[COL_RANK_GROUP] as Int
            )
        }

        return visDataRows
    }
}
