package com.hartwig.hmftools.qsee.vis

import org.apache.pdfbox.pdmodel.PDDocument
import org.junit.Assert.assertEquals
import org.junit.Rule
import org.junit.Test
import org.junit.rules.TemporaryFolder
import java.io.File

class QseeReportTest
{
    @get:Rule
    val tempFolder: TemporaryFolder = TemporaryFolder()

    @Test
    fun canWriteReportPerRunCombination()
    {
        val outputDir: File = tempFolder.root
        QseeReportTestApplication.main(arrayOf(outputDir.absolutePath))

        val reportFiles: List<File> = outputDir.listFiles { file -> file.name.endsWith(".pdf") }!!.toList()
        val actualPageCounts: Map<String, Int> = reportFiles.associate { file -> file.name to pageCount(file) }

        val expectedPageCounts: Map<String, Int> = mapOf(
            "COLO829v004T_MODIFIED.qsee.vis.report.tumor_only_without_cohort.pdf" to 2,
            "COLO829v004T_MODIFIED.qsee.vis.report.tumor_normal_with_cohort.pdf" to 2,
        )

        assertEquals(expectedPageCounts, actualPageCounts)
    }

    private fun pageCount(pdfFile: File): Int
    {
        val pageCount: Int = PDDocument.load(pdfFile).use { document -> document.numberOfPages }
        return pageCount
    }
}
