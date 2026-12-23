package com.hartwig.hmftools.qsee.vis

import java.io.File
import java.io.IOException

import com.hartwig.hmftools.common.perf.TaskExecutor
import com.hartwig.hmftools.common.utils.config.ConfigBuilder
import com.hartwig.hmftools.qsee.common.QseeConstants.APP_NAME
import com.hartwig.hmftools.qsee.common.QseeConstants.QC_LOGGER
import com.hartwig.hmftools.qsee.common.QseeFileCommon
import com.hartwig.hmftools.qsee.common.QseeFileCommon.MULTISAMPLE_SAMPLE_ID
import com.hartwig.hmftools.qsee.vis.core.LegendPlot
import com.hartwig.hmftools.qsee.vis.data.VisDataLoader
import com.hartwig.hmftools.qsee.vis.feature.BaseQualRecalibrationPlot
import com.hartwig.hmftools.qsee.vis.feature.CoverageDistributionPlot
import com.hartwig.hmftools.qsee.vis.feature.DiscordantFragFreqPlot
import com.hartwig.hmftools.qsee.vis.feature.DuplicateFreqPlot
import com.hartwig.hmftools.qsee.vis.feature.FragLengthDistributionPlot
import com.hartwig.hmftools.qsee.vis.feature.GcBiasPlot
import com.hartwig.hmftools.qsee.vis.feature.MissedGeneVariantPlot
import com.hartwig.hmftools.qsee.vis.feature.MsIndelErrorPlot
import com.hartwig.hmftools.qsee.vis.feature.SummaryTablePlot
import com.hartwig.hmftools.common.plot.PageSizing
import com.hartwig.hmftools.common.plot.PlotPdfWriter
import com.hartwig.hmftools.common.plot.canvas.CanvasCell
import com.hartwig.hmftools.common.plot.canvas.CanvasGrid
import com.hartwig.hmftools.common.plot.canvas.CanvasPage
import com.hartwig.hmftools.common.plot.canvas.CanvasPlot
import com.hartwig.hmftools.common.plot.canvas.Side
import org.apache.pdfbox.io.MemoryUsageSetting
import org.apache.pdfbox.multipdf.PDFMergerUtility
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.letsPlot.Figure
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.intern.figure.SubPlotsFigure

class QseeVisualiser(private val config: QseeVisualiserConfig)
{
    private val isSinglePatient: Boolean = config.TumorIds.size <= 1 && config.ReferenceIds.size <= 1

    fun run()
    {
        QC_LOGGER.info("Plotting QC metrics")

        val reportTasks: MutableList<Runnable> = mutableListOf()
        val reportFiles: MutableList<File> = mutableListOf()

        for((sampleIndex, tumorId) in config.TumorIds.withIndex())
        {
            val referenceId: String? = if(config.ReferenceIds.isEmpty()) null else config.ReferenceIds[sampleIndex]
            val reportPath: String = QseeFileCommon.generateFilename(config.OutputDir, tumorId, REPORT_FILE_ID, config.OutputId, REPORT_FILE_EXTENSION)

            val reportFile = File(reportPath)
            reportFiles.add(reportFile)

            val reportTask = Runnable { createReport(tumorId, referenceId, reportPath) }
            reportTasks.add(reportTask)
        }

        TaskExecutor.executeRunnables(reportTasks, config.Threads)

        if(!isSinglePatient && config.MergePlots)
            mergeReports(reportFiles)

        QC_LOGGER.info("Completed plotting QC metrics")
    }

    private fun createReport(tumorId: String, referenceId: String?, reportPath: String)
    {
        val visDataPath: String = getVisDataPath(tumorId)
        val sampleIds: Set<String> = setOfNotNull(tumorId, referenceId)
        val visData: AnyFrame = VisDataLoader.load(visDataPath, config.CohortPercentilesFile, sampleIds)

        QC_LOGGER.info("Combining plots")

        val page1: Figure = createPage1(tumorId, visData)
        val page2: Figure = createPage2(tumorId, visData)
        val pages: List<Figure> = listOf(page1, page2)

        val pdfWriter = PlotPdfWriter(PageSizing.FitToPlot(pxPerInch = PX_PER_INCH))
        pdfWriter.write(plots = pages, pdfPath = reportPath)
    }

    private fun createPage1(tumorId: String, visData: AnyFrame): SubPlotsFigure
    {
        val summaryTable: Figure = SummaryTablePlot.create(visData)

        val coverage: Plot = CoverageDistributionPlot.create(visData)
        val gcBias: Plot = GcBiasPlot.create(visData)
        val duplicateFreq: Plot = DuplicateFreqPlot.create(visData)
        val fragLength: Plot = FragLengthDistributionPlot.create(visData)

        val discordantFragFreqPlot: Plot = DiscordantFragFreqPlot.create(visData)
        val discordantFragFreq: CanvasPlot = CanvasPlot.fromPlot(discordantFragFreqPlot).free(setOf(Side.LEFT))

        val missedGeneVariantPlot: Plot = MissedGeneVariantPlot.create(visData)
        val missedGeneVariant: CanvasPlot = CanvasPlot.fromPlot(missedGeneVariantPlot).free(setOf(Side.LEFT))

        val msIndelErrorPlots: Figure = MsIndelErrorPlot.create(visData)

        val bqrByOriginalBaseQual: Figure = BaseQualRecalibrationPlot.ByOriginalBaseQual.create(visData)

        val simplePlots = CanvasGrid(
            rows = listOf(
                listOf(coverage, gcBias, duplicateFreq),
                listOf(fragLength, discordantFragFreq, missedGeneVariant)
            )
        )

        val bottomRow = CanvasGrid(
            rows = listOf(
                listOf(bqrByOriginalBaseQual, msIndelErrorPlots)
            )
        )

        val featurePlots = CanvasGrid(
            rows = listOf(
                listOf(simplePlots),
                listOf(bottomRow)
            )
        )

        val legend: Plot = LegendPlot.create(showQcStatus = true)

        val pagePlots = CanvasGrid(
            rows = listOf(
                listOf(summaryTable, featurePlots, legend)
            ),
            widths = listOf(2.0, 6.0, 0.75)
        )

        val titledPagePlots: CanvasCell = ReportTitle.add(pagePlots, tumorId, visData)

        val canvasPage = CanvasPage(
            rootCell = titledPagePlots,
            pageWidth = PAGE_WIDTH_INCHES * PX_PER_INCH,
            pageHeight = PAGE_HEIGHT_INCHES * PX_PER_INCH,
        )

        val page: SubPlotsFigure = canvasPage.arrange()
        return page
    }

    private fun createPage2(tumorId: String, visData: AnyFrame): SubPlotsFigure
    {
        val bqrByTrinucleotideContext: Figure = BaseQualRecalibrationPlot.ByTrinucleotideContext.create(visData)

        val legend: Plot = LegendPlot.create(showQcStatus = false)

        val pagePlots = CanvasGrid(
            rows = listOf(
                listOf(bqrByTrinucleotideContext, legend)
            ),
            widths = listOf(12.0, 1.0)
        )

        val titledPagePlots: CanvasCell = ReportTitle.add(pagePlots, tumorId, visData)

        val canvasPage = CanvasPage(
            rootCell = titledPagePlots,
            pageWidth = PAGE_WIDTH_INCHES * PX_PER_INCH,
            pageHeight = PAGE_HEIGHT_INCHES * PX_PER_INCH,
        )

        val page: SubPlotsFigure = canvasPage.arrange()
        return page
    }

    private fun getVisDataPath(tumorId: String): String
    {
        val existingVisDataFile: String? = config.VisDataFile
        if(existingVisDataFile != null)
        {
            QC_LOGGER.debug("Using existing vis data file: {}", existingVisDataFile)
            return existingVisDataFile
        }

        val sampleId: String = if(isSinglePatient) tumorId else MULTISAMPLE_SAMPLE_ID
        val visDataPath: String = VisDataFile.generateFilename(config.OutputDir, sampleId, config.OutputId)
        return visDataPath
    }

    private fun mergeReports(reportFiles: List<File>)
    {
        val destinationPath: String = QseeFileCommon.generateFilename(
            config.OutputDir, MULTISAMPLE_SAMPLE_ID, REPORT_FILE_ID, config.OutputId, REPORT_FILE_EXTENSION)

        try
        {
            QC_LOGGER.info("Merging reports to file: {}", destinationPath)

            val merger = PDFMergerUtility()
            merger.destinationFileName = destinationPath

            for(reportFile in reportFiles)
                merger.addSource(reportFile)

            val memoryUsage: MemoryUsageSetting = MemoryUsageSetting.setupMainMemoryOnly()
            merger.mergeDocuments(memoryUsage)
        }
        catch(e: IOException)
        {
            QC_LOGGER.error("Failed to merge reports to file: {}", destinationPath, e)
            System.exit(1)
        }
        finally
        {
            for(reportFile in reportFiles)
            {
                if(!reportFile.exists())
                    continue

                QC_LOGGER.debug("Deleting report file: {}", reportFile)
                reportFile.delete()
            }
        }
    }

    companion object
    {
        private const val PAGE_WIDTH_INCHES: Double = 18.0
        private const val PAGE_HEIGHT_INCHES: Double = 10.0
        private const val PX_PER_INCH: Double = 192.0

        private const val REPORT_FILE_ID: String = "vis.report"
        private const val REPORT_FILE_EXTENSION: String = "pdf"

        @JvmStatic
        fun main(args: Array<String>)
        {
            val configBuilder = ConfigBuilder(APP_NAME)
            QseeVisualiserConfig.registerConfig(configBuilder)
            configBuilder.checkAndParseCommandLine(args)

            val config = QseeVisualiserConfig(configBuilder)
            val visualiser = QseeVisualiser(config)
            visualiser.run()
        }
    }
}
