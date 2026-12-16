package com.hartwig.hmftools.qsee.vis

import com.hartwig.hmftools.common.driver.panel.DriverGenePanelConfig.DRIVER_GENE_PANEL
import com.hartwig.hmftools.common.utils.config.CommonConfig.REFERENCE
import com.hartwig.hmftools.common.utils.config.CommonConfig.SAMPLE_DATA_DIR_CFG
import com.hartwig.hmftools.common.utils.config.CommonConfig.TUMOR
import com.hartwig.hmftools.common.utils.config.ConfigBuilder
import com.hartwig.hmftools.common.utils.file.FileWriterUtils.OUTPUT_DIR
import com.hartwig.hmftools.common.utils.file.FileWriterUtils.OUTPUT_ID
import com.hartwig.hmftools.qsee.QseeApplication
import com.hartwig.hmftools.qsee.QseeConfig
import com.hartwig.hmftools.qsee.cohort.CohortPercentilesFile.COHORT_PERCENTILES_FILE_CFG
import com.hartwig.hmftools.qsee.common.QseeConstants.APP_NAME
import com.hartwig.hmftools.qsee.common.QseeConstants.QC_LOGGER
import com.hartwig.hmftools.qsee.common.SampleType
import com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.DUPLICATE_READS
import com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.MAPPED_PROPORTION
import com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.MEAN_COVERAGE
import com.hartwig.hmftools.qsee.status.QcStatusType
import com.hartwig.hmftools.qsee.threshold.ThresholdRegistry
import java.io.File
import java.net.URL

object QseeReportTestApplication
{
    private const val TUMOR_ID: String = "COLO829v004T_MODIFIED"
    private const val REFERENCE_ID: String = "COLO829v004R_MODIFIED"

    private val PIPELINE_OUTPUT_DIR: String = resourcePath("/pipeline_output")
    private val DRIVER_GENE_PANEL_FILE: String = resourcePath("/driver_gene_panel.mini.38.tsv")
    private val COHORT_PERCENTILES_FILE: String = resourcePath("/qsee.cohort.percentiles.mini.tsv.gz")

    private class RunCombination(val name: String, val withReference: Boolean, val withCohort: Boolean)

    private val COMBINATIONS: List<RunCombination> = listOf(
        RunCombination(name="tumor_only_without_cohort", withReference = false, withCohort = false),
        RunCombination(name="tumor_normal_with_cohort", withReference = true, withCohort = true),
    )

    @JvmStatic
    fun main(args: Array<String>)
    {
        val outputDir: String = args[0]
        File(outputDir).mkdirs()

        for(combination in COMBINATIONS)
        {
            run(combination, outputDir)
        }
    }

    private fun run(combination: RunCombination, outputDir: String)
    {
        val args: MutableList<String> = mutableListOf(
            "-$TUMOR", TUMOR_ID,
            "-$SAMPLE_DATA_DIR_CFG", PIPELINE_OUTPUT_DIR,
            "-$DRIVER_GENE_PANEL", DRIVER_GENE_PANEL_FILE,
            "-$OUTPUT_DIR", outputDir,
            "-$OUTPUT_ID", combination.name,
        )

        if(combination.withReference)
            args.addAll(listOf("-$REFERENCE", REFERENCE_ID))

        if(combination.withCohort)
            args.addAll(listOf("-$COHORT_PERCENTILES_FILE_CFG", COHORT_PERCENTILES_FILE))

        val configBuilder = ConfigBuilder(APP_NAME)
        QseeConfig.registerConfig(configBuilder)
        QseeVisualiserConfig.registerConfig(configBuilder)
        configBuilder.checkAndParseCommandLine(args.toTypedArray())

        val config = QseeConfig(configBuilder)
        modifyThresholds(config.QcThresholds)

        QseeApplication(config, QseeVisualiserConfig(configBuilder)).run()

        QC_LOGGER.info("Wrote test report({}) to: {}", combination.name, outputDir)
    }

    private fun modifyThresholds(thresholds: ThresholdRegistry)
    {
        thresholds.modifyThreshold(MAPPED_PROPORTION.name, SampleType.TUMOR, QcStatusType.FAIL, 1.0)
        thresholds.modifyThreshold(MEAN_COVERAGE.name, SampleType.NORMAL, QcStatusType.WARN, 40.0)
        thresholds.modifyThreshold(DUPLICATE_READS.name, SampleType.TUMOR, QcStatusType.WARN, 0.1)
    }

    private fun resourcePath(resource: String): String
    {
        val resourceUrl: URL = QseeReportTestApplication::class.java.getResource(resource)!!
        val resourceFile = File(resourceUrl.toURI())
        return resourceFile.absolutePath
    }
}
