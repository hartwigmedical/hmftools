package com.hartwig.hmftools.redux.methyl;

import static com.hartwig.hmftools.common.genome.refgenome.RefGenomeSource.REF_GENOME;
import static com.hartwig.hmftools.common.genome.refgenome.RefGenomeSource.addRefGenomeFile;
import static com.hartwig.hmftools.common.perf.TaskExecutor.addThreadOptions;
import static com.hartwig.hmftools.common.perf.TaskExecutor.parseThreads;
import static com.hartwig.hmftools.common.region.SpecificRegions.addSpecificChromosomesRegionsConfig;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.LOG_READ_IDS;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.LOG_READ_IDS_DESC;
import static com.hartwig.hmftools.common.utils.file.FileWriterUtils.addOutputOptions;
import static com.hartwig.hmftools.common.utils.file.FileWriterUtils.parseOutputDir;
import static com.hartwig.hmftools.redux.methyl.MethylConstants.DEFAULT_METHYL_BASE_QUAL_THRESHOLD;

import com.hartwig.hmftools.common.genome.refgenome.RefGenomeSource;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeVersion;
import com.hartwig.hmftools.common.utils.config.ConfigBuilder;
import com.hartwig.hmftools.common.utils.config.ConfigUtils;

public class MethlyConfig
{
    public final String BamFile;
    public final String RefGenomeFile;
    public final RefGenomeSource RefGenome;
    public final RefGenomeVersion RefGenVersion;

    public final String OutputDir;
    public final String OutputFile;
    public final int Threads;

    public final boolean UseBqrRegions;
    public final String VariantFile;

    private static final String BAM_FILE = "bam_file";
    private static final String OUTPUT_FILE = "output_file";
    private static final String VARIANT_FILE = "variant_file";
    private static final String USE_BQR_REGIONS = "use_bqr_regions";
    private static final String BASE_QUAL_THRESHOLD = "bq_threshold";

    public MethlyConfig(final ConfigBuilder configBuilder)
    {
        BamFile = configBuilder.getValue(BAM_FILE);
        RefGenomeFile = configBuilder.getValue(REF_GENOME);
        RefGenome = RefGenomeSource.loadRefGenome(RefGenomeFile);
        RefGenVersion = RefGenomeSource.deriveRefGenomeVersion(RefGenome);
        VariantFile = configBuilder.getValue(VARIANT_FILE);

        OutputDir = parseOutputDir(configBuilder);
        OutputFile = configBuilder.getValue(OUTPUT_FILE);
        Threads = parseThreads(configBuilder);

        MethylConstants.METHYL_BASE_QUAL_THRESHOLD = configBuilder.getInteger(BASE_QUAL_THRESHOLD);

        UseBqrRegions = configBuilder.hasFlag(USE_BQR_REGIONS);
    }

    public static void registerConfig(final ConfigBuilder configBuilder)
    {
        configBuilder.addPath(BAM_FILE, true, "BAM file path");
        configBuilder.addPath(VARIANT_FILE, false, "Simple variant TSV");
        configBuilder.addConfigItem(OUTPUT_FILE, true, "Output TSV");
        configBuilder.addFlag(USE_BQR_REGIONS, "Run over BQR regions");
        configBuilder.addInteger(BASE_QUAL_THRESHOLD, "Base qual lower threshold", DEFAULT_METHYL_BASE_QUAL_THRESHOLD);
        addRefGenomeFile(configBuilder, true);

        addOutputOptions(configBuilder);
        ConfigUtils.addLoggingOptions(configBuilder);
        addSpecificChromosomesRegionsConfig(configBuilder);
        configBuilder.addConfigItem(LOG_READ_IDS, LOG_READ_IDS_DESC);
        addThreadOptions(configBuilder);
    }
}
