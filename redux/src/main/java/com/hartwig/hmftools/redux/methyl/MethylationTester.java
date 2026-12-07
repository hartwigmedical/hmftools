package com.hartwig.hmftools.redux.methyl;

import static java.lang.String.format;
import static java.lang.String.valueOf;

import static com.hartwig.hmftools.common.genome.refgenome.RefGenomeSource.REF_GENOME;
import static com.hartwig.hmftools.common.genome.refgenome.RefGenomeSource.addRefGenomeFile;
import static com.hartwig.hmftools.common.perf.PerformanceCounter.runTimeMinsStr;
import static com.hartwig.hmftools.common.perf.TaskExecutor.addThreadOptions;
import static com.hartwig.hmftools.common.perf.TaskExecutor.parseThreads;
import static com.hartwig.hmftools.common.region.PartitionUtils.partitionChromosome;
import static com.hartwig.hmftools.common.region.SpecificRegions.addSpecificChromosomesRegionsConfig;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.LOG_READ_IDS;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.LOG_READ_IDS_DESC;
import static com.hartwig.hmftools.common.utils.file.CommonFields.FLD_CHROMOSOME;
import static com.hartwig.hmftools.common.utils.file.CommonFields.FLD_POSITION;
import static com.hartwig.hmftools.common.utils.file.FileDelimiters.ITEM_DELIM;
import static com.hartwig.hmftools.common.utils.file.FileDelimiters.TSV_DELIM;
import static com.hartwig.hmftools.common.utils.file.FileWriterUtils.addOutputOptions;
import static com.hartwig.hmftools.common.utils.file.FileWriterUtils.closeBufferedWriter;
import static com.hartwig.hmftools.common.utils.file.FileWriterUtils.createBufferedWriter;
import static com.hartwig.hmftools.common.utils.file.FileWriterUtils.parseOutputDir;
import static com.hartwig.hmftools.redux.ReduxConfig.APP_NAME;
import static com.hartwig.hmftools.redux.ReduxConfig.RD_LOGGER;
import static com.hartwig.hmftools.redux.ReduxConstants.BQR_CHR_END_BUFFER;
import static com.hartwig.hmftools.redux.ReduxConstants.BQR_SAMPLE_SIZE;

import java.io.BufferedWriter;
import java.io.IOException;
import java.util.List;
import java.util.StringJoiner;
import java.util.concurrent.Callable;
import java.util.stream.Collectors;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.genome.chromosome.HumanChromosome;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeCoordinates;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeSource;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeVersion;
import com.hartwig.hmftools.common.perf.TaskExecutor;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.common.region.SpecificRegions;
import com.hartwig.hmftools.common.utils.config.ConfigBuilder;
import com.hartwig.hmftools.common.utils.config.ConfigUtils;

public class MethylationTester
{
    public MethylationTester(final ConfigBuilder configBuilder)
    {
        String bamFile = configBuilder.getValue(BAM_FILE);
        String refGenomeFile = configBuilder.getValue(REF_GENOME);
        RefGenomeSource refGenome = RefGenomeSource.loadRefGenome(refGenomeFile);
        RefGenomeVersion refGenVersion = RefGenomeSource.deriveRefGenomeVersion(refGenome);

        String outputDir = parseOutputDir(configBuilder);
        String outputFile = configBuilder.getValue(OUTPUT_FILE);
        int threads = parseThreads(configBuilder);

        BufferedWriter writer = initialiseWriter(outputFile);

        long startTimeMs = System.currentTimeMillis();

        List<ChrBaseRegion> regions = loadRegions(configBuilder, refGenVersion);

        RD_LOGGER.info("Methylation tester running on {} regions on {} threads", regions.size(), threads);

        List<SiteBamProcessor> siteProcessors = Lists.newArrayList();

        for(ChrBaseRegion region : regions)
        {
            SiteBamProcessor siteBamProcessor = new SiteBamProcessor(refGenome, bamFile, refGenomeFile, writer);

            siteBamProcessor.initialiseRegion(region);

            siteProcessors.add(siteBamProcessor);
        }

        List<Callable<Void>> threadTasks = siteProcessors.stream().collect(Collectors.toList());

        if(!TaskExecutor.executeTasks(threadTasks, threads))
        {
            RD_LOGGER.error("failed to run site processing");
            System.exit(1);
        }

        closeBufferedWriter(writer);

        RD_LOGGER.info("Methylation tester complete, mins({})", runTimeMinsStr(startTimeMs));
    }

    private static final int PARTITION_SIZE = 1_000_000;

    private List<ChrBaseRegion> loadRegions(final ConfigBuilder configBuilder, final RefGenomeVersion refGenVersion)
    {
        List<ChrBaseRegion> regions = Lists.newArrayList();

        if(configBuilder.hasFlag(USE_BQR_REGIONS))
        {
            RefGenomeCoordinates refGenomeCoordinates = RefGenomeCoordinates.refGenomeCoordinates(refGenVersion);

            for(HumanChromosome chromosome : HumanChromosome.values())
            {
                if(chromosome.isAllosome())
                    continue;

                String chrStr = refGenVersion.versionedChromosome(chromosome.toString());

                int chrLength = refGenomeCoordinates.length(chrStr);

                int chrRegionEnd = chrLength - BQR_CHR_END_BUFFER;
                int chrRegionStart = chrRegionEnd - BQR_SAMPLE_SIZE;

                regions.add(new ChrBaseRegion(chrStr, chrRegionStart, chrRegionEnd));
            }
        }
        else
        {
            // otherwise partition entire BAM or specified regions / chromosomes

            SpecificRegions specificRegions = SpecificRegions.from(configBuilder);

            for(HumanChromosome chromosome : HumanChromosome.values())
            {
                String chromosomeStr = refGenVersion.versionedChromosome(chromosome.toString());

                if(specificRegions.excludeChromosome(chromosomeStr))
                    continue;

                regions.addAll(partitionChromosome(chromosomeStr, refGenVersion, specificRegions.Regions, PARTITION_SIZE));
            }
        }

        return regions;
    }

    private BufferedWriter initialiseWriter(final String outputFile)
    {
        BufferedWriter writer = null;

        try
        {
            writer = createBufferedWriter(outputFile);

            // header:
            StringJoiner sj = new StringJoiner(TSV_DELIM);
            sj.add(FLD_CHROMOSOME);
            sj.add(FLD_POSITION);

            sj.add("TotalFwdCount").add("TotalRevCount").add("RefFwdCount").add("RefRevCount");

            sj.add("CtoTFwd_Count");
            sj.add("CtoTFwd_AvgBaseQual");
            sj.add("GtoARev_Count");
            sj.add("GtoARev_AvgBaseQual");

            sj.add("CtoNonTFwd_Count");
            sj.add("CtoNonTFwd_AvgBaseQual");
            sj.add("GtoNonARev_Count");
            sj.add("GtoNonARev_AvgBaseQual");

            sj.add("OtherMutations");

            writer.write(sj.toString());
            writer.newLine();
        }
        catch(IOException e)
        {
            RD_LOGGER.error("failed to open methylation site writer: {}", e.toString());
            System.exit(1);
        }

        return writer;
    }

    public synchronized static void writeSiteResults(final BufferedWriter writer, final List<CpGSite> sites)
    {
        try
        {
            for(CpGSite site : sites)
            {
                StringJoiner sj = new StringJoiner(TSV_DELIM);
                sj.add(site.chromosome());
                sj.add(valueOf(site.position()));
                sj.add(valueOf(site.totalForwardCount()));
                sj.add(valueOf(site.totalReverseCount()));
                sj.add(valueOf(site.refForwardCount()));
                sj.add(valueOf(site.refReverseCount()));

                sj.add(valueOf(site.mutationCtoT().Count));
                sj.add(valueOf(site.mutationCtoT().averageBaseQual()));
                sj.add(valueOf(site.mutationGtoA().Count));
                sj.add(valueOf(site.mutationGtoA().averageBaseQual()));

                List<MutationData> otherMutations = site.otherMutations();

                MutationData cToNonT = site.mutationCtoNonT();
                MutationData gToNonA = site.mutationGtoNonA();

                sj.add(valueOf(cToNonT != null ? cToNonT.Count : 0));
                sj.add(valueOf(cToNonT != null ? cToNonT.averageBaseQual() : 0));

                sj.add(valueOf(gToNonA != null ? gToNonA.Count : 0));
                sj.add(valueOf(gToNonA != null ? gToNonA.averageBaseQual() : 0));

                StringJoiner otherMuts = new StringJoiner(ITEM_DELIM);

                for(MutationData mutation : otherMutations)
                {
                    otherMuts.add(format("%s%s=%d abq=%d",
                            mutation.Alt,
                            mutation.Orient == null ? "Inv" : (mutation.Orient.isForward() ? "Fwd" : "Rev"),
                            mutation.Count, mutation.averageBaseQual()));
                }

                sj.add(otherMuts.toString());

                writer.write(sj.toString());
                writer.newLine();
            }
        }
        catch(IOException e)
        {
            RD_LOGGER.error("failed to write site data: {}", e.toString());
        }
    }

    private static final String BAM_FILE = "bam_file";
    private static final String OUTPUT_FILE = "output_file";
    private static final String USE_BQR_REGIONS = "use_bqr_regions";

    public static void main(final String[] args)
    {
        ConfigBuilder configBuilder = new ConfigBuilder(APP_NAME);

        configBuilder.addPath(BAM_FILE, true, "BAM file path");
        configBuilder.addConfigItem(OUTPUT_FILE, true, "Output TSV");
        configBuilder.addFlag(USE_BQR_REGIONS, "Run over BQR regions");
        addRefGenomeFile(configBuilder, true);

        addOutputOptions(configBuilder);
        ConfigUtils.addLoggingOptions(configBuilder);
        addSpecificChromosomesRegionsConfig(configBuilder);
        configBuilder.addConfigItem(LOG_READ_IDS, LOG_READ_IDS_DESC);
        addThreadOptions(configBuilder);

        configBuilder.checkAndParseCommandLine(args);

        MethylationTester methylationTester = new MethylationTester(configBuilder);
        // methylationTester.run();
    }

}
