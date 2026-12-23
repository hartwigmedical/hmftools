package com.hartwig.hmftools.cup.vis

import java.io.File
import java.net.URL

import com.hartwig.hmftools.common.plot.PageSizing
import com.hartwig.hmftools.common.plot.PlotPdfWriter
import com.hartwig.hmftools.cup.vis.data.ClassifierGroup
import com.hartwig.hmftools.cup.vis.data.DataType
import com.hartwig.hmftools.cup.vis.data.VisDataLoader
import com.hartwig.hmftools.cup.vis.data.VisDataRow
import org.jetbrains.letsPlot.intern.figure.SubPlotsFigure

object CuppaVisualiserTestApplication
{
    private val VIS_DATA_FILE: String = resourcePath("/vis_data/COLO829v003T.cuppa.vis_data.with_dummy_rna_preds.tsv")

    private val PDF_WRITER = PlotPdfWriter(PageSizing.FitToPlot(pxPerInch = CuppaVisualiser.PX_PER_INCH))

    @JvmStatic
    fun main(args: Array<String>)
    {
        val outputDir: String = args[0]
        File(outputDir).mkdirs()

        val visDataRows: List<VisDataRow> = VisDataLoader.load(VIS_DATA_FILE)
        val sampleId: String = visDataRows.firstNotNullOf { it.sampleId }

        writePdf(visDataRows, File(outputDir, "$sampleId.cuppa.vis.pdf"))

        val multiSampleRows: List<VisDataRow> = createDnaAndDnaRnaSamples(visDataRows, sampleId)
        writePdf(multiSampleRows, File(outputDir, "multi_sample.cuppa.vis.pdf"))
    }

    private fun createDnaAndDnaRnaSamples(visDataRows: List<VisDataRow>, sampleId: String): List<VisDataRow>
    {
        val sampleRows: List<VisDataRow> = visDataRows.filter { it.sampleId != null }
        val sharedRows: List<VisDataRow> = visDataRows.filter { it.sampleId == null }

        // DNA-only mode (pycuppa clf_group=dna) keeps only DNA probability rows
        val dnaRows: List<VisDataRow> = sampleRows.filter { it.dataType != DataType.PROB || it.classifierGroup == ClassifierGroup.DNA }
        val dnaSampleRows: List<VisDataRow> = dnaRows.map { it.copy(sampleId = "${sampleId}_DNA") }
        val dnaRnaSampleRows: List<VisDataRow> = sampleRows.map { it.copy(sampleId = "${sampleId}_DNA_RNA") }

        val multiSampleRows: List<VisDataRow> = dnaSampleRows + dnaRnaSampleRows + sharedRows
        return multiSampleRows
    }

    private fun writePdf(visDataRows: List<VisDataRow>, pdfFile: File)
    {
        val visualiser = CuppaVisualiser(visDataRows)

        val sampleIds: List<String> = visDataRows.mapNotNull { it.sampleId }.distinct()
        val pages: List<SubPlotsFigure> = sampleIds.map { visualiser.createPage(it) }

        PDF_WRITER.write(plots = pages, pdfPath = pdfFile.absolutePath)
    }

    private fun resourcePath(resource: String): String
    {
        val resourceUrl: URL = CuppaVisualiserTestApplication::class.java.getResource(resource)!!
        val resourceFile = File(resourceUrl.toURI())
        return resourceFile.absolutePath
    }
}
