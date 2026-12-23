package com.hartwig.hmftools.common.plot

import java.io.File

import org.apache.pdfbox.pdmodel.PDDocument
import org.apache.pdfbox.pdmodel.common.PDRectangle
import org.jetbrains.letsPlot.geom.geomPoint
import org.jetbrains.letsPlot.ggsize
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.letsPlot
import org.junit.Assert.assertEquals
import org.junit.Rule
import org.junit.Test
import org.junit.rules.TemporaryFolder

class PlotPdfWriterTest
{
    @get:Rule
    val tempFolder: TemporaryFolder = TemporaryFolder()

    private val plot: Plot = letsPlot(mapOf("x" to listOf(0), "y" to listOf(0))) { x = "x"; y = "y" } +
            geomPoint() +
            ggsize(960, 480)

    @Test
    fun fitToPlotPageSizeFollowsPlotSize()
    {
        val pdfFile: File = tempFolder.newFile("plot.pdf")
        val pdfWriter = PlotPdfWriter(PageSizing.FitToPlot(pxPerInch = 96.0))
        pdfWriter.write(plots = listOf(plot), pdfPath = pdfFile.absolutePath)

        val pageSize: PDRectangle = readPageSize(pdfFile)

        assertEquals(10.0 * POINTS_PER_INCH, pageSize.width.toDouble(), TOLERANCE)
        assertEquals(5.0 * POINTS_PER_INCH, pageSize.height.toDouble(), TOLERANCE)
    }

    @Test
    fun fixedPageSizeMatchesGivenSize()
    {
        val pdfFile: File = tempFolder.newFile("plot.pdf")
        val pdfWriter = PlotPdfWriter(PageSizing.Fixed(PDRectangle.A4))
        pdfWriter.write(plots = listOf(plot), pdfPath = pdfFile.absolutePath)

        val pageSize: PDRectangle = readPageSize(pdfFile)

        assertEquals(PDRectangle.A4.width.toDouble(), pageSize.width.toDouble(), TOLERANCE)
        assertEquals(PDRectangle.A4.height.toDouble(), pageSize.height.toDouble(), TOLERANCE)
    }

    private fun readPageSize(pdfFile: File): PDRectangle
    {
        val pageSize: PDRectangle = PDDocument.load(pdfFile).use { document -> document.getPage(0).mediaBox }
        return pageSize
    }

    companion object
    {
        private const val POINTS_PER_INCH: Double = 72.0
        private const val TOLERANCE: Double = 0.5
    }
}
