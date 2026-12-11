package com.hartwig.hmftools.qsee.vis

import com.hartwig.hmftools.qsee.common.QseeConstants.QC_LOGGER
import com.hartwig.hmftools.qsee.vis.data.VisDataLoader
import com.hartwig.hmftools.qsee.vis.feature.BaseQualRecalibrationPlot
import com.hartwig.hmftools.qsee.vis.feature.CoverageDistributionPlot
import com.hartwig.hmftools.qsee.vis.feature.DiscordantFragFreqPlot
import com.hartwig.hmftools.qsee.vis.feature.DuplicateFreqPlot
import com.hartwig.hmftools.qsee.vis.feature.FeaturePlot
import com.hartwig.hmftools.qsee.vis.feature.FragLengthDistributionPlot
import com.hartwig.hmftools.qsee.vis.feature.GcBiasPlot
import com.hartwig.hmftools.qsee.vis.feature.MissedGeneVariantPlot
import com.hartwig.hmftools.qsee.vis.feature.MsIndelErrorPlot
import com.hartwig.hmftools.qsee.vis.patchwork.PlotLayout
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.letsPlot.Figure
import org.jetbrains.letsPlot.export.ggsave

object PlotDevRunner
{
    private const val PX_PER_INCH: Double = 96.0

    private val DEFAULT_PLOT_SIZE_INCHES: Pair<Double, Double> = Pair(6.0, 4.0)

    // Roughly the size of these plots in the report
    private val PLOT_SIZE_INCHES: Map<String, Pair<Double, Double>> = mapOf(
        "bqr_by_orig_qual" to Pair(5.5, 6.0),
        "bqr_by_trinuc_context" to Pair(15.5, 10.0),
    )

    private val PLOTS: Map<String, FeaturePlot> = mapOf(
        "coverage" to CoverageDistributionPlot,
        "fragment_length" to FragLengthDistributionPlot,
        "duplicate_frequency" to DuplicateFreqPlot,
        "gc_bias" to GcBiasPlot,
        "discordant_frag_frequency" to DiscordantFragFreqPlot,
        "missed_gene_variant" to MissedGeneVariantPlot,
        "ms_indel_error_rates" to MsIndelErrorPlot.Rates,
        "ms_indel_error_bias" to MsIndelErrorPlot.Bias,
        "bqr_by_orig_qual" to BaseQualRecalibrationPlot.ByOriginalBaseQual,
        "bqr_by_trinuc_context" to BaseQualRecalibrationPlot.ByTrinucleotideContext,
    )

    @JvmStatic
    fun main(args: Array<String>)
    {
        val visDataFile: String = args[0]
        val cohortPercentilesFile: String = args[1]
        val outputDir: String = args[2]
        val sampleIds: Set<String> = args.drop(3).toSet()

        val visDataWithCohort: AnyFrame = VisDataLoader.load(visDataFile, cohortPercentilesFile, sampleIds)
        renderPlots(visDataWithCohort, "$outputDir/with_cohort")

        val visDataWithoutCohort: AnyFrame = VisDataLoader.load(visDataFile, null, sampleIds)
        renderPlots(visDataWithoutCohort, "$outputDir/without_cohort")
    }

    private fun renderPlots(visData: AnyFrame, outputDir: String)
    {
        for((plotName, featurePlot) in PLOTS)
        {
            val plot: Figure = featurePlot.create(visData)
            val plotSize: Pair<Double, Double> = PLOT_SIZE_INCHES[plotName] ?: DEFAULT_PLOT_SIZE_INCHES

            val plotLayout: PlotLayout = PlotLayout(pageWidth = plotSize.first * PX_PER_INCH, pageHeight = plotSize.second * PX_PER_INCH)
            val page: Figure = plotLayout.compose(plots = listOf(plot), ncol = 1)

            val svgFile: String = ggsave(page, "$plotName.svg", path = outputDir)
            QC_LOGGER.info("Wrote plot: {}", svgFile)
        }
    }
}
