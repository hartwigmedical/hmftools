package com.hartwig.hmftools.wisp;

import static java.lang.String.format;

import static com.hartwig.hmftools.common.genome.refgenome.RefGenomeSource.REF_GENOME;
import static com.hartwig.hmftools.common.genome.refgenome.RefGenomeSource.REF_GENOME_CFG_DESC;
import static com.hartwig.hmftools.common.genome.refgenome.RefGenomeSource.loadRefGenome;
import static com.hartwig.hmftools.common.sequencing.SequencingType.ILLUMINA;
import static com.hartwig.hmftools.common.sequencing.SequencingType.SEQUENCING_TYPE_CFG;
import static com.hartwig.hmftools.common.sequencing.SequencingType.ULTIMA;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.AMBER_DIR_CFG;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.AMBER_DIR_DESC;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.COBALT_DIR_CFG;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.COBALT_DIR_DESC;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.PATIENT;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.PATIENT_DESC;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.PURPLE_DIR_CFG;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.PURPLE_DIR_DESC;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.REFERENCE;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.REFERENCE_DESC;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.SAMPLE_DATA_DIR_CFG;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.SAMPLE_DATA_DIR_DESC;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.TUMOR;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.TUMOR_DESC;
import static com.hartwig.hmftools.common.utils.config.ConfigUtils.SAMPLE_ID_FILE;
import static com.hartwig.hmftools.common.utils.config.ConfigUtils.convertWildcardSamplePath;
import static com.hartwig.hmftools.common.utils.file.FileDelimiters.ITEM_DELIM;
import static com.hartwig.hmftools.common.utils.file.FileDelimiters.TSV_EXTENSION;
import static com.hartwig.hmftools.common.utils.file.FileWriterUtils.OUTPUT_DIR;
import static com.hartwig.hmftools.common.utils.file.FileWriterUtils.OUTPUT_ID;
import static com.hartwig.hmftools.common.utils.file.FileWriterUtils.addOutputOptions;
import static com.hartwig.hmftools.common.utils.file.FileWriterUtils.checkAddDirSeparator;
import static com.hartwig.hmftools.common.perf.TaskExecutor.addThreadOptions;
import static com.hartwig.hmftools.common.perf.TaskExecutor.parseThreads;
import static com.hartwig.hmftools.common.utils.file.FileWriterUtils.pathFromFile;
import static com.hartwig.hmftools.wisp.common.CommonUtils.CT_LOGGER;
import static com.hartwig.hmftools.wisp.WispConstants.DEFAULT_BQR_MIN_QUAL;
import static com.hartwig.hmftools.wisp.SampleData.sampleIdsFromStr;
import static com.hartwig.hmftools.wisp.WispConstants.DEFAULT_NOISE_READS_PER_MILLION;
import static com.hartwig.hmftools.wisp.WispConstants.DEFAULT_NOISE_READS_PER_MILLION_DUAL_STRAND;
import static com.hartwig.hmftools.wisp.WriteType.CN_WRITE_TYPES;
import static com.hartwig.hmftools.wisp.WriteType.LOH_WRITE_TYPES;
import static com.hartwig.hmftools.wisp.WriteType.SOMATIC_WRITE_TYPES;

import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Set;
import java.util.stream.Collectors;

import com.google.common.annotations.VisibleForTesting;
import com.google.common.collect.Lists;
import com.google.common.collect.Sets;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeInterface;
import com.hartwig.hmftools.common.sequencing.SequencingType;
import com.hartwig.hmftools.common.utils.config.ConfigBuilder;
import com.hartwig.hmftools.common.variant.SimpleVariant;

public class WispConfig
{
    public final List<SampleData> Samples;

    public final List<PurityMethod> PurityMethods;

    public final String SampleDataDir;
    public final String SomaticVcf;
    public final String SomaticDir; // if different from sample data dir and not specifying a VCF path
    public final String BqrDir;
    public final boolean SkipBqr;
    public final String PurpleDir;
    public final String AmberDir;
    public final String CobaltDir;
    public final String FragmentLengthDir;
    public final List<SimpleVariant> ExcludedSomatics;

    public final String OutputDir;
    public final String PlotDir;
    public final String OutputId;
    public final RefGenomeInterface RefGenome;
    public final Set<WriteType> WriteTypes;
    public final double NoiseReadsPerMillion;
    public final double NoiseReadsPerMillionDualStrand;
    public final double GcRatioMin;
    public final int BqrQualThreshold;
    public final boolean SkipSubclonalFilter;
    public final boolean ApplyRefVariantFilters;
    public final boolean WriteAllSummaryMethods;
    public final boolean AllowMissingSamples;
    public final boolean DisableDualFragments;
    public final boolean SkipReferenceId;
    public final boolean SkipMosaics;
    public final boolean InferVcfReferenceId;
    public final int Threads;

    public static SequencingType SEQUENCING_TYPE = ILLUMINA;

    private static final String AMBER_EXTRA_TUMOR_ID = "amber_extra_tumor_id";
    private static final String SAMPLES = "samples";
    private static final String PURITY_METHODS = "purity_methods";
    private static final String SOMATIC_VCF = "somatic_vcf";
    private static final String SOMATIC_DIR = "somatic_dir";
    private static final String BQR_DIR = "bqr_dir";
    private static final String FRAG_LENGTH_DIR = "frag_length_dir";
    private static final String SKIP_BQR = "skip_bqr";
    private static final String PLOT_DIR = "plot_dir";
    private static final String NOISE_READS_PER_MILLION = "noise_per_mill";
    private static final String NOISE_READS_PER_MILLION_DUAL = "noise_per_mill_dual";
    private static final String GC_RATIO_MIN = "gc_ratio_min";
    private static final String WRITE_TYPES = "write_types";
    private static final String WRITE_ALL_SUMMARY_METHODS = "write_all_summary_methods";
    private static final String BQR_QUAL_THRESHOLD = "bqr_qual_threshold";
    private static final String SKIP_SUBCLONAL_FILTER = "skip_subclonal_filter";
    private static final String APPLY_REF_VARIANT_FILTERS = "apply_ref_variant_filters";
    private static final String ALLOW_MISSING_SAMPLES = "allow_missing_samples";
    private static final String DISABLE_DUAL_FRAGS = "disable_dual_frags";
    private static final String EXCLUDED_SOMATICS_FILE = "excluded_somatics";
    private static final String INFER_VCF_REFERENCE_ID = "infer_vcf_reference_id";
    private static final String SKIP_REFERENCE_ID = "skip_reference_id";
    private static final String SKIP_MOSAICS = "skip_mosaics";

    // support for old config names until next version
    private static final String PATIENT_ID_OLD_CFG = "patient_id";
    private static final String TUMOR_ID_OLD_CFG = "tumor_id";
    private static final String REFERENCE_ID_OLD_CFG = "reference_id";

    public WispConfig(final ConfigBuilder configBuilder)
    {
        SampleDataDir = checkAddDirSeparator(configBuilder.getValue(SAMPLE_DATA_DIR_CFG));

        GcRatioMin = configBuilder.getDecimal(GC_RATIO_MIN);

        InferVcfReferenceId = configBuilder.hasFlag(INFER_VCF_REFERENCE_ID);
        SkipReferenceId = configBuilder.hasFlag(SKIP_REFERENCE_ID);

        Samples = Lists.newArrayList();
        loadSampleData(configBuilder);

        PurityMethods = Lists.newArrayList();

        if(configBuilder.hasValue(PURITY_METHODS))
        {
            Arrays.stream(configBuilder.getValue(PURITY_METHODS).split(ITEM_DELIM, -1))
                    .forEach(x -> PurityMethods.add(PurityMethod.valueOf(x)));
        }
        else
        {
            Arrays.stream(PurityMethod.values()).forEach(x -> PurityMethods.add(x));
        }

        SomaticVcf = configBuilder.getValue(SOMATIC_VCF);

        if(configBuilder.hasValue(SOMATIC_DIR))
        {
            SomaticDir = checkAddDirSeparator(configBuilder.getValue(SOMATIC_DIR));
        }
        else if(SampleDataDir != null)
        {
            SomaticDir = SampleDataDir;
        }
        else
        {
            SomaticDir = pathFromFile(SomaticVcf);
        }

        PurpleDir = checkAddDirSeparator(configBuilder.getValue(PURPLE_DIR_CFG, SampleDataDir));
        AmberDir = checkAddDirSeparator(configBuilder.getValue(AMBER_DIR_CFG, SampleDataDir));
        CobaltDir = checkAddDirSeparator(configBuilder.getValue(COBALT_DIR_CFG, SampleDataDir));
        BqrDir = checkAddDirSeparator(configBuilder.getValue(BQR_DIR, SomaticDir));
        FragmentLengthDir = checkAddDirSeparator(configBuilder.getValue(FRAG_LENGTH_DIR, SomaticDir));
        OutputDir = checkAddDirSeparator(configBuilder.getValue(OUTPUT_DIR, SampleDataDir));
        OutputId = configBuilder.getValue(OUTPUT_ID);

        SEQUENCING_TYPE = SequencingType.valueOf(configBuilder.getValue(SEQUENCING_TYPE_CFG));

        PlotDir = checkAddDirSeparator(configBuilder.getValue(PLOT_DIR, OutputDir));

        CT_LOGGER.debug("writing results to outputDir({}) and plots({})", OutputDir, PlotDir);

        RefGenome = configBuilder.hasValue(REF_GENOME) ? loadRefGenome(configBuilder.getValue(REF_GENOME)) : null;

        NoiseReadsPerMillion = configBuilder.getDecimal(NOISE_READS_PER_MILLION);
        NoiseReadsPerMillionDualStrand = configBuilder.getDecimal(NOISE_READS_PER_MILLION_DUAL);

        BqrQualThreshold = configBuilder.getInteger(BQR_QUAL_THRESHOLD);
        SkipBqr = configBuilder.hasFlag(SKIP_BQR);
        SkipSubclonalFilter = configBuilder.hasFlag(SKIP_SUBCLONAL_FILTER);
        ApplyRefVariantFilters = configBuilder.hasFlag(APPLY_REF_VARIANT_FILTERS);
        AllowMissingSamples = configBuilder.hasFlag(ALLOW_MISSING_SAMPLES);
        DisableDualFragments = configBuilder.hasFlag(DISABLE_DUAL_FRAGS);
        SkipMosaics = configBuilder.hasFlag(SKIP_MOSAICS);

        WriteTypes = Sets.newHashSet();

        if(configBuilder.hasValue(WRITE_TYPES))
        {
            String writeTypes = configBuilder.getValue(WRITE_TYPES);

            if(writeTypes.equals(WriteType.ALL))
            {
                if(PurityMethods.contains(PurityMethod.SOMATIC_VARIANT))
                    WriteTypes.addAll(SOMATIC_WRITE_TYPES);

                if(PurityMethods.contains(PurityMethod.COPY_NUMBER))
                    WriteTypes.addAll(CN_WRITE_TYPES);

                if(PurityMethods.contains(PurityMethod.AMBER_LOH))
                    WriteTypes.addAll(LOH_WRITE_TYPES);
            }
            else
            {
                Arrays.stream(writeTypes.split(ITEM_DELIM, -1)).forEach(x -> WriteTypes.add(WriteType.valueOf(x)));
            }
        }

        WriteAllSummaryMethods = configBuilder.hasFlag(WRITE_ALL_SUMMARY_METHODS);

        if(PurityMethods.contains(PurityMethod.AMBER_LOH) && AmberDir == null)
        {
            CT_LOGGER.error("Amber LOH method requires Amber directory");
            System.exit(1);
        }

        if(PurityMethods.contains(PurityMethod.COPY_NUMBER) && CobaltDir == null)
        {
            CT_LOGGER.error("Copy Number method requires Cobalt directory");
            System.exit(1);
        }

        if(PurityMethods.contains(PurityMethod.SOMATIC_VARIANT) && SomaticDir == null && SomaticVcf == null)
        {
            CT_LOGGER.error("Somatic Variants method requires VCF file or directory");
            System.exit(1);
        }

        Threads = parseThreads(configBuilder);

        if(configBuilder.hasValue(EXCLUDED_SOMATICS_FILE))
        {
            ExcludedSomatics = Lists.newArrayList();

            try
            {
                ExcludedSomatics.addAll(SimpleVariant.loadSimpleVariants(configBuilder.getValue(EXCLUDED_SOMATICS_FILE)));
            }
            catch(Exception e)
            {
                CT_LOGGER.error("failed to load excluded variants: {}", e.toString());
                System.exit(1);
            }

            CT_LOGGER.info("excluding {} somatic variants", ExcludedSomatics.size());
        }
        else
        {
            ExcludedSomatics = Collections.emptyList();
        }
    }

    public static boolean isUltima() { return SEQUENCING_TYPE == ULTIMA; }

    public boolean writeType(final WriteType writeType) { return WriteTypes.contains(writeType); }
    public boolean hasSyntheticTumor() { return (PurpleDir == null || PurpleDir.isEmpty()) && OutputDir != null; }
    public boolean multiplePatients() { return Samples.size() > 1; }
    public boolean multipleSamples() { return multiplePatients() || Samples.stream().mapToInt(x -> x.SampleIds.size()).sum() > 1; }

    public String getPurpleDir(final String sampleId) { return convertWildcardSamplePath(PurpleDir, sampleId); }
    public String getAmberDir(final String sampleId) { return convertWildcardSamplePath(AmberDir, sampleId); }
    public String getSomaticVcf(final String sampleId) { return convertWildcardSamplePath(SomaticVcf, sampleId); }
    public String getCobaltDir(final String sampleId) { return convertWildcardSamplePath(CobaltDir, sampleId); }

    public double noiseRate(boolean useDual)
    {
        return (useDual ? NoiseReadsPerMillionDualStrand : NoiseReadsPerMillion) / 1_000_000d;
    }

    public boolean writePurityMethodData(final PurityMethod method)
    {
        return PurityMethods.contains(method) || WriteAllSummaryMethods;
    }

    private void loadSampleData(final ConfigBuilder configBuilder)
    {
        if(configBuilder.hasValue(SAMPLE_ID_FILE))
        {
            String filename = configBuilder.getValue(SAMPLE_ID_FILE);

            if(!Files.exists(Paths.get(filename)))
                filename = SampleDataDir + filename;

            Samples.addAll(SampleData.loadSampleDataFile(filename));

            if(!SkipReferenceId && !InferVcfReferenceId)
            {
                for(SampleData sampleData : Samples)
                {
                    if(!sampleData.hasReference())
                    {
                        CT_LOGGER.info("patient({}) missing required reference ID", sampleData.PatientId);
                        System.exit(1);
                    }
                }
            }
        }
        else
        {
            String patientId = configBuilder.getValue(PATIENT, configBuilder.getValue(PATIENT_ID_OLD_CFG));
            String referenceId = configBuilder.getValue(REFERENCE, configBuilder.getValue(REFERENCE_ID_OLD_CFG));
            String tumorId = configBuilder.getValue(TUMOR, configBuilder.getValue(TUMOR_ID_OLD_CFG));

            if(referenceId == null)
            {
                if(!SkipReferenceId && !InferVcfReferenceId)
                {
                    CT_LOGGER.info("patient({}) missing required reference ID", patientId);
                    System.exit(1);
                }
            }

            Samples.add(new SampleData(
                    patientId, tumorId, referenceId,
                    sampleIdsFromStr(configBuilder.getValue(SAMPLES)),
                    "", GcRatioMin > 0,
                    configBuilder.getValue(AMBER_EXTRA_TUMOR_ID)));
        }

        CT_LOGGER.info("loaded {} patients and {} samples",
                Samples.size(), Samples.stream().mapToInt(x -> x.SampleIds.size()).sum());
    }

    public String formFilename(final FileType fileType)
    {
        String fileName = fileType.isPlotData() ? PlotDir : OutputDir;

        if(multiplePatients())
        {
            fileName += "wisp_cohort.";
        }
        else if(Samples.get(0).SampleIds.size() > 1)
        {
            fileName += format("%s.wisp.", Samples.get(0).PatientId);
        }
        else
        {
            fileName += format("%s_%s.wisp.", Samples.get(0).PatientId, Samples.get(0).SampleIds.get(0));
        }

        fileName += fileType.fileId();

        if(OutputId != null)
            fileName += "." + OutputId;

        fileName += TSV_EXTENSION;

        return fileName;
    }

    public static void addConfig(final ConfigBuilder configBuilder)
    {
        configBuilder.addConfigItem(SAMPLE_ID_FILE, false, "Patient and sample data file: PatientId,TumorId,ReferenceId,SampleIds");
        configBuilder.addConfigItem(PATIENT, false, PATIENT_DESC);
        configBuilder.addConfigItem(TUMOR, false, TUMOR_DESC);
        configBuilder.addConfigItem(REFERENCE, false, REFERENCE_DESC);

        configBuilder.addConfigItem(PATIENT_ID_OLD_CFG, false, "Patient ID, use 'patient' instead");
        configBuilder.addConfigItem(TUMOR_ID_OLD_CFG, false, "Original tumor ID, use 'tumor' instead");
        configBuilder.addConfigItem(REFERENCE_ID_OLD_CFG, false, "Original reference ID, use 'reference' instead");

        configBuilder.addConfigItem(AMBER_EXTRA_TUMOR_ID, false, "Secondary Amber tumor ID");
        configBuilder.addConfigItem(SAMPLES, false, "List of sample IDs separated by ','");

        SequencingType.registerConfig(configBuilder);

        configBuilder.addConfigItem(
                PURITY_METHODS, false,
                "List of purity methods separated by ',' default(all) from: "
                        + Arrays.stream(PurityMethod.values()).map(x -> x.toString()).collect(Collectors.joining(",")));

        configBuilder.addConfigItem(SOMATIC_VCF, false, "Somatic VCF files, separated by ','", "");
        configBuilder.addConfigItem(SOMATIC_DIR, false, "Somatic VCF directory");
        configBuilder.addConfigItem(SAMPLE_DATA_DIR_CFG, false, SAMPLE_DATA_DIR_DESC);
        configBuilder.addConfigItem(PURPLE_DIR_CFG, false, PURPLE_DIR_DESC);
        configBuilder.addConfigItem(AMBER_DIR_CFG, false, AMBER_DIR_DESC);
        configBuilder.addConfigItem(COBALT_DIR_CFG, false, COBALT_DIR_DESC);
        configBuilder.addConfigItem(BQR_DIR, false, "Directory for Sage BQR files");
        configBuilder.addConfigItem(FRAG_LENGTH_DIR, false, "Directory for Sage fragment length files");
        configBuilder.addConfigItem(PLOT_DIR, false, "Plot output directory, defaults to sample or output dir");

        configBuilder.addConfigItem(
                WRITE_TYPES, "Output file types: default(none), 'ALL' or set separated by ',': "
                        + Arrays.stream(WriteType.values()).map(x -> x.toString()).collect(Collectors.joining(",")));

        configBuilder.addPath(REF_GENOME, true, REF_GENOME_CFG_DESC);
        configBuilder.addPath(EXCLUDED_SOMATICS_FILE, false, "File with somatic variants to ignore");

        configBuilder.addDecimal(
                NOISE_READS_PER_MILLION, "Expected reads-per-million from noise", DEFAULT_NOISE_READS_PER_MILLION);

        configBuilder.addInteger(BQR_QUAL_THRESHOLD, "BQR qual threshold", DEFAULT_BQR_MIN_QUAL);
        configBuilder.addFlag(SKIP_SUBCLONAL_FILTER, "Skip subclonal filter for somatics");
        configBuilder.addFlag(APPLY_REF_VARIANT_FILTERS, "For externally validated variants, only apply qual-per-AD and chip filteres");
        configBuilder.addFlag(DISABLE_DUAL_FRAGS, "Disable use of dual fragments in purity calcs");
        configBuilder.addFlag(SKIP_MOSAICS, "Disable the mosaics routine");
        configBuilder.addFlag(ALLOW_MISSING_SAMPLES, "Continue if samples are missing data");
        configBuilder.addFlag(INFER_VCF_REFERENCE_ID, "Infer reference ID from VCF's first entry if not specified");
        configBuilder.addFlag(SKIP_REFERENCE_ID, "Set to intentionally not supply a reference ID");

        configBuilder.addDecimal(
                NOISE_READS_PER_MILLION_DUAL,
                "Expected reads-per-million from noise for dual-strand reads", DEFAULT_NOISE_READS_PER_MILLION_DUAL_STRAND);

        configBuilder.addDecimal(GC_RATIO_MIN,"GC ratio minimum permitted, recommend 0.4 for panel samples", 0);

        configBuilder.addFlag(WRITE_ALL_SUMMARY_METHODS, "Write empty summary data for non-configured purity methods");
        configBuilder.addFlag(SKIP_BQR, "Skip BQR adjustment for somatic variants");

        addOutputOptions(configBuilder);
        addThreadOptions(configBuilder);
    }

    @VisibleForTesting
    public WispConfig(final RefGenomeInterface refGenome)
    {
        this(refGenome, 0);
    }

    @VisibleForTesting
    public WispConfig(final RefGenomeInterface refGenome, double gcRatioMin)
    {
        SampleDataDir = null;

        Samples = Lists.newArrayList();
        PurityMethods = Lists.newArrayList();
        SomaticVcf = null;
        SomaticDir = null;
        PurpleDir = null;
        AmberDir = null;
        CobaltDir = null;
        BqrDir = null;
        FragmentLengthDir = null;
        OutputDir = null;
        OutputId = "";

        SEQUENCING_TYPE = ILLUMINA;

        PlotDir = null;

        RefGenome = refGenome;

        NoiseReadsPerMillion = DEFAULT_NOISE_READS_PER_MILLION;
        NoiseReadsPerMillionDualStrand = DEFAULT_NOISE_READS_PER_MILLION_DUAL_STRAND;

        GcRatioMin = gcRatioMin;
        BqrQualThreshold = DEFAULT_BQR_MIN_QUAL;
        SkipBqr = false;
        SkipSubclonalFilter = false;
        ApplyRefVariantFilters = false;
        AllowMissingSamples = false;
        DisableDualFragments = false;

        WriteTypes = Sets.newHashSet();
        WriteAllSummaryMethods = false;
        Threads = 0;
        ExcludedSomatics = Collections.emptyList();
        InferVcfReferenceId = false;
        SkipReferenceId = false;
        SkipMosaics = false;
    }
}
