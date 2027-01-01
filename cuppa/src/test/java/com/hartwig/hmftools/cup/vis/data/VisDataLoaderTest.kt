package com.hartwig.hmftools.cup.vis.data

import com.google.common.io.Resources
import org.junit.Assert.assertEquals
import org.junit.Test

class VisDataLoaderTest
{
    private val visDataRows: List<VisDataRow> = VisDataLoader.load(
        Resources.getResource("vis_data/COLO829v003T.cuppa.vis_data.with_dummy_rna_preds.tsv").path
    )

    @Test
    fun rowsParsedPerDataType()
    {
        val expectedProbRow = VisDataRow(
            sampleId = SAMPLE_ID,
            dataType = DataType.PROB,
            classifierGroup = ClassifierGroup.COMBINED,
            classifierName = ClassifierName.COMBINED,
            featureName = null,
            featureValue = null,
            cancerType = "Anogenital",
            dataValue = 0.0,
            rank = 3,
            rankGroup = 0
        )

        val expectedCrossValidationRow = VisDataRow(
            sampleId = null,
            dataType = DataType.CV_PERFORMANCE,
            classifierGroup = ClassifierGroup.DNA,
            classifierName = ClassifierName.DNA_COMBINED,
            featureName = "n_total",
            featureValue = null,
            cancerType = "Anogenital",
            dataValue = 128.0,
            rank = 18,
            rankGroup = 31
        )

        val expectedSignatureRow = VisDataRow(
            sampleId = SAMPLE_ID,
            dataType = DataType.SIG_QUANTILE,
            classifierGroup = null,
            classifierName = null,
            featureName = "AID/APOBEC (SBS2/13)",
            featureValue = 3847.5,
            cancerType = "Anogenital",
            dataValue = 0.539475066,
            rank = 37,
            rankGroup = 8
        )

        assertEquals(expectedProbRow, firstRowOf(DataType.PROB))
        assertEquals(expectedCrossValidationRow, firstRowOf(DataType.CV_PERFORMANCE))
        assertEquals(expectedSignatureRow, firstRowOf(DataType.SIG_QUANTILE))
    }

    private fun firstRowOf(dataType: DataType): VisDataRow
    {
        return visDataRows.first { it.dataType == dataType }
    }

    @Test
    fun allRowsLoaded()
    {
        assertEquals(1360, visDataRows.size)
        assertEquals(setOf(SAMPLE_ID, null), visDataRows.map { it.sampleId }.toSet())
    }

    companion object
    {
        private const val SAMPLE_ID: String = "COLO829v003T"
    }
}
