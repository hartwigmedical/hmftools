package com.hartwig.hmftools.qsee.vis

import com.hartwig.hmftools.qsee.common.QseeConstants.QC_LOGGER
import com.hartwig.hmftools.qsee.vis.data.VisDataLoader
import com.hartwig.hmftools.qsee.vis.feature.CoverageDistributionPlot
import com.hartwig.hmftools.qsee.vis.feature.DiscordantFragFreqPlot
import com.hartwig.hmftools.qsee.vis.feature.DuplicateFreqPlot
import com.hartwig.hmftools.qsee.vis.feature.FeaturePlot
import com.hartwig.hmftools.qsee.vis.feature.FragLengthDistributionPlot
import com.hartwig.hmftools.qsee.vis.feature.GcBiasPlot
import com.hartwig.hmftools.qsee.vis.feature.MissedGeneVariantPlot
import com.hartwig.hmftools.qsee.vis.feature.MsIndelErrorPlot
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.letsPlot.Figure
import org.jetbrains.letsPlot.export.ggsave

object PlotDevRunner
{
    private const val PLOT_WIDTH_INCHES: Double = 6.0
    private const val PLOT_HEIGHT_INCHES: Double = 4.0

    private val PLOTS: Map<String, FeaturePlot> = mapOf(
        "coverage" to CoverageDistributionPlot,
        "fragment_length" to FragLengthDistributionPlot,
        "duplicate_frequency" to DuplicateFreqPlot,
        "gc_bias" to GcBiasPlot,
        "discordant_frag_frequency" to DiscordantFragFreqPlot,
        "missed_gene_variant" to MissedGeneVariantPlot,
        "ms_indel_error_rates" to MsIndelErrorPlot.Rates,
        "ms_indel_error_bias" to MsIndelErrorPlot.Bias,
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
            val svgFile: String = ggsave(plot, "$plotName.svg", w = PLOT_WIDTH_INCHES, h = PLOT_HEIGHT_INCHES, unit = "in", path = outputDir)
            QC_LOGGER.info("Wrote plot: {}", svgFile)
        }
    }
}
