package com.hartwig.hmftools.cup.vis

import com.hartwig.hmftools.common.plot.PageSizing
import com.hartwig.hmftools.common.plot.PlotPdfWriter
import com.hartwig.hmftools.common.plot.canvas.CanvasCell
import com.hartwig.hmftools.common.plot.canvas.CanvasGrid
import com.hartwig.hmftools.common.plot.canvas.CanvasPage
import com.hartwig.hmftools.common.plot.canvas.Side
import com.hartwig.hmftools.common.utils.config.ConfigBuilder
import com.hartwig.hmftools.cup.common.CupConstants.APP_NAME
import com.hartwig.hmftools.cup.common.CupConstants.CUP_LOGGER
import com.hartwig.hmftools.cup.vis.data.DataType
import com.hartwig.hmftools.cup.vis.data.VisDataLoader
import com.hartwig.hmftools.cup.vis.data.VisDataRow
import com.hartwig.hmftools.cup.vis.section.CrossValidationSection
import com.hartwig.hmftools.cup.vis.section.FeatureContributionSection
import com.hartwig.hmftools.cup.vis.section.HeatmapSection
import com.hartwig.hmftools.cup.vis.section.ProbabilitySection
import com.hartwig.hmftools.cup.vis.section.SignatureSection
import org.jetbrains.letsPlot.Figure
import org.jetbrains.letsPlot.geom.geomBlank
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.intern.figure.SubPlotsFigure
import org.jetbrains.letsPlot.letsPlot
import org.jetbrains.letsPlot.themes.elementText
import org.jetbrains.letsPlot.themes.themeVoid

class CuppaVisualiser(private val visDataRows: List<VisDataRow>)
{
    private val sampleIds: List<String> = visDataRows.mapNotNull { it.sampleId }.distinct()

    fun writePdf(pdfPath: String)
    {
        require(pdfPath.endsWith(PDF_EXTENSION)) { "plot file($pdfPath) must end with $PDF_EXTENSION" }

        val pages: List<SubPlotsFigure> = sampleIds.map { createPage(it) }

        val pdfWriter = PlotPdfWriter(PageSizing.FitToPlot(pxPerInch = PX_PER_INCH))
        pdfWriter.write(plots = pages, pdfPath = pdfPath)
    }

    private fun createPage(sampleId: String): SubPlotsFigure
    {
        val sampleRows: List<VisDataRow> = visDataRows.filter { it.sampleId == sampleId }

        val probabilityRows: List<VisDataRow> = rowsOfType(sampleRows, DataType.PROB)
        val cancerTypes: List<String> = probabilityRows.map { it.cancerType }.distinct()
        val snvCount: Double = getSnvCount(sampleRows)

        val sections: List<HeatmapSection> = listOf(
            ProbabilitySection.create(probabilityRows, cancerTypes, snvCount),
            SignatureSection.create(rowsOfType(sampleRows, DataType.SIG_QUANTILE), cancerTypes, snvCount),
            FeatureContributionSection.create(rowsOfType(sampleRows, DataType.FEAT_CONTRIB), cancerTypes),
            CrossValidationSection.create(rowsOfType(visDataRows, DataType.CV_PERFORMANCE), cancerTypes),
        )

        val blankCorner: Plot = letsPlot() + geomBlank() + themeVoid()

        val gridRows: MutableList<List<Figure>> = mutableListOf()
        val gridHeights: MutableList<Double> = mutableListOf()

        for(section in sections)
        {
            if(section.topAnnotation != null)
            {
                gridRows.add(listOf(blankCorner, section.topAnnotation))
                gridHeights.add(TOP_ANNOTATION_HEIGHT)
            }

            gridRows.add(listOf(section.leftAnnotation, section.heatmap))
            gridHeights.add(section.rowCount.toDouble())
        }

        val grid = CanvasGrid(
            rows = gridRows,
            widths = listOf(LEFT_ANNOTATION_WIDTH, cancerTypes.size.toDouble()),
            heights = gridHeights,
            cellSpacing = CELL_SPACING
        )

        val rootCell: CanvasCell = if(sampleIds.size > 1)
            grid.annotate(Side.TOP, sampleId, SAMPLE_TITLE_TEXT)
        else
            grid

        val totalRowCount: Double = gridHeights.sum()
        val pageWidthInches: Double = cancerTypes.size * WIDTH_INCHES_PER_COLUMN + FIXED_WIDTH_INCHES
        val pageHeightInches: Double = totalRowCount * HEIGHT_INCHES_PER_ROW + FIXED_HEIGHT_INCHES

        val canvasPage = CanvasPage(
            rootCell = rootCell,
            pageWidth = pageWidthInches * PX_PER_INCH,
            pageHeight = pageHeightInches * PX_PER_INCH,
            margin = PAGE_MARGIN_INCHES * PX_PER_INCH
        )

        val page: SubPlotsFigure = canvasPage.arrange()
        return page
    }

    private fun rowsOfType(rows: List<VisDataRow>, dataType: DataType): List<VisDataRow>
    {
        return rows.filter { it.dataType == dataType }
    }

    private fun getSnvCount(sampleRows: List<VisDataRow>): Double
    {
        val snvCountRow: VisDataRow? = sampleRows.firstOrNull { it.featureName?.endsWith(SNV_COUNT_FEATURE_SUFFIX) == true }
        requireNotNull(snvCountRow) { "feature(*$SNV_COUNT_FEATURE_SUFFIX) not found in vis data" }

        val snvCount: Double = snvCountRow.featureValue!!
        return snvCount
    }

    companion object
    {
        private const val PX_PER_INCH: Double = 300.0
        private const val PDF_EXTENSION: String = ".pdf"
        private const val WIDTH_INCHES_PER_COLUMN: Double = 0.35
        private const val HEIGHT_INCHES_PER_ROW: Double = 0.2
        private const val FIXED_WIDTH_INCHES: Double = 6.0
        private const val FIXED_HEIGHT_INCHES: Double = 3.5
        private const val PAGE_MARGIN_INCHES: Double = 0.05

        private const val CELL_SPACING: Double = 15.0
        private const val TOP_ANNOTATION_HEIGHT: Double = 1.0
        private const val LEFT_ANNOTATION_WIDTH: Double = 3.0

        private const val SNV_COUNT_FEATURE_SUFFIX: String = "snv_count"

        private const val SAMPLE_TITLE_SIZE: Double = 60.0
        private const val SAMPLE_TITLE_MARGIN_BOTTOM: Double = 20.0

        private val SAMPLE_TITLE_TEXT: Map<String, Any> = elementText(
            face = "bold", size = SAMPLE_TITLE_SIZE, hjust = 0,
            margin = listOf(0, 0, SAMPLE_TITLE_MARGIN_BOTTOM, 0)
        )

        @JvmStatic
        fun run(config: CuppaVisualiserConfig)
        {
            CUP_LOGGER.info("Plotting predictions")

            val visDataRows: List<VisDataRow> = VisDataLoader.load(config.VisDataFile)
            val visualiser = CuppaVisualiser(visDataRows)
            visualiser.writePdf(config.PlotFile)

            CUP_LOGGER.info("Completed plotting predictions")
        }

        @JvmStatic
        fun main(args: Array<String>)
        {
            val configBuilder = ConfigBuilder(APP_NAME)
            CuppaVisualiserConfig.registerConfig(configBuilder)
            configBuilder.checkAndParseCommandLine(args)

            val config = CuppaVisualiserConfig(configBuilder)
            run(config)
        }
    }
}
