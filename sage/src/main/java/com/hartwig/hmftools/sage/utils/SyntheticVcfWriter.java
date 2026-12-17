package com.hartwig.hmftools.sage.utils;

import static java.lang.String.format;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.NUM_MUTATONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.genome.refgenome.RefGenomeSource.REF_GENOME;
import static com.hartwig.hmftools.common.genome.refgenome.RefGenomeSource.REF_GENOME_CFG_DESC;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.SAMPLE;
import static com.hartwig.hmftools.common.utils.config.CommonConfig.SAMPLE_DESC;
import static com.hartwig.hmftools.common.utils.config.ConfigUtils.addLoggingOptions;
import static com.hartwig.hmftools.common.utils.config.VersionInfo.fromAppName;
import static com.hartwig.hmftools.common.variant.CommonVcfTags.PASS_FILTER;
import static com.hartwig.hmftools.common.variant.SageVcfTags.AVG_EDGE_DISTANCE_PERC;
import static com.hartwig.hmftools.common.variant.SageVcfTags.AVG_RECALIBRATED_BASE_QUAL;
import static com.hartwig.hmftools.common.variant.SageVcfTags.MAP_QUAL_FACTOR;
import static com.hartwig.hmftools.common.variant.SageVcfTags.MIN_COORDS_COUNT;
import static com.hartwig.hmftools.common.variant.SageVcfTags.READ_CONTEXT_COUNT;
import static com.hartwig.hmftools.common.variant.SageVcfTags.READ_CONTEXT_QUALITY;
import static com.hartwig.hmftools.common.variant.SageVcfTags.READ_STRAND_BIAS;
import static com.hartwig.hmftools.common.variant.SageVcfTags.UMI_TYPE_COUNTS;
import static com.hartwig.hmftools.sage.ReferenceData.loadRefGenome;
import static com.hartwig.hmftools.sage.SageCommon.APP_NAME;
import static com.hartwig.hmftools.sage.SageCommon.SG_LOGGER;
import static com.hartwig.hmftools.sage.SageConstants.DEFAULT_FLANK_LENGTH;
import static com.hartwig.hmftools.sage.vcf.VariantContextFactory.NO_CALL;
import static com.hartwig.hmftools.sage.vcf.VcfTags.AVG_FINAL_ALT_MAP_QUAL;
import static com.hartwig.hmftools.sage.vcf.VcfTags.AVG_FINAL_BASE_QUAL;
import static com.hartwig.hmftools.sage.vcf.VcfTags.AVG_READ_MAP_QUALITY;
import static com.hartwig.hmftools.sage.vcf.VcfTags.AVG_SEQ_TECH_BASE_QUAL;
import static com.hartwig.hmftools.sage.vcf.VcfTags.FRAG_STRAND_BIAS;
import static com.hartwig.hmftools.sage.vcf.VcfTags.MAX_READ_EDGE_DISTANCE;
import static com.hartwig.hmftools.sage.vcf.VcfTags.READ_CONTEXT_IMPROPER_PAIR;
import static com.hartwig.hmftools.sage.vcf.VcfTags.READ_CONTEXT_JITTER;
import static com.hartwig.hmftools.sage.vcf.VcfTags.SIMPLE_ALT_COUNT;
import static com.hartwig.hmftools.sage.vcf.VcfTags.TUMOR_QUALITY_PROB;

import java.io.IOException;
import java.util.Collections;
import java.util.List;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.genome.chromosome.HumanChromosome;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.common.utils.config.ConfigBuilder;
import com.hartwig.hmftools.common.utils.config.VersionInfo;
import com.hartwig.hmftools.common.variant.SimpleVariant;
import com.hartwig.hmftools.sage.common.RefSequence;
import com.hartwig.hmftools.sage.common.VariantReadContext;
import com.hartwig.hmftools.sage.common.VariantReadContextBuilder;
import com.hartwig.hmftools.sage.vcf.CandidateSerialisation;
import com.hartwig.hmftools.sage.candidate.Candidate;
import com.hartwig.hmftools.common.variant.VariantTier;
import com.hartwig.hmftools.sage.vcf.VariantVCF;

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import htsjdk.variant.variantcontext.writer.VariantContextWriter;
import htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder;
import htsjdk.variant.vcf.VCFConstants;
import htsjdk.variant.vcf.VCFHeader;

public class SyntheticVcfWriter
{
    private final String mSampleId;
    private final String mOutputVcfFile;
    private final String mInputFilename;

    private final IndexedFastaSequenceFile mRefGenome;
    private final List<SimpleVariant> mVariants;
    private final VariantContextWriter mWriter;

    private static final String OUTPUT_VCF_FILE = "output_vcf_file";
    private static final String INPUT_FILE = "input_file";

    public SyntheticVcfWriter(final ConfigBuilder configBuilder)
    {
        mOutputVcfFile = configBuilder.getValue(OUTPUT_VCF_FILE);
        mInputFilename = configBuilder.getValue(INPUT_FILE);
        mSampleId = configBuilder.getValue(SAMPLE);

        mRefGenome = loadRefGenome(configBuilder.getValue(REF_GENOME));
        mVariants = Lists.newArrayList();

        mWriter = initialiseVcf();
    }

    public void run()
    {
        loadVariants();

        if(mVariants.isEmpty())
            return;

        SG_LOGGER.info("build ref context for {} variants", mVariants.size());

        for(SimpleVariant variant : mVariants)
        {
            buildAndWriteVariant(variant);
        }

        mWriter.close();

        SG_LOGGER.info("compilation complete");
    }

    private void loadVariants()
    {
        try
        {
            mVariants.addAll(SimpleVariant.loadSimpleVariants(mInputFilename));
        }
        catch(IOException e)
        {
            SG_LOGGER.error("failed to read variant file({}): {}", mInputFilename, e.toString());
        }

        Collections.sort(mVariants);
    }

    private VariantContextWriter initialiseVcf()
    {
        SAMSequenceDictionary sequenceDictionary = mRefGenome.getSequenceDictionary();

        VariantContextWriter writer = new VariantContextWriterBuilder().setOutputFile(mOutputVcfFile)
                .setReferenceDictionary(sequenceDictionary)
                .build();

        VersionInfo version = fromAppName(APP_NAME);
        VCFHeader header = VariantVCF.createHeader(version.version(), List.of(mSampleId), false);

        SAMSequenceDictionary condensedDictionary = new SAMSequenceDictionary();
        for(SAMSequenceRecord sequence : sequenceDictionary.getSequences())
        {
            if(HumanChromosome.contains(sequence.getContig()))
            {
                condensedDictionary.addSequence(sequence);
            }
        }

        header.setSequenceDictionary(condensedDictionary);
        writer.writeHeader(header);

        return writer;
    }

    private void buildAndWriteVariant(final SimpleVariant variant)
    {
        Genotype genotype = new GenotypeBuilder(mSampleId)
                .DP(0)
                .AD(new int[] { 0, 0 })
                .attribute(READ_CONTEXT_QUALITY, 0)
                .attribute(READ_CONTEXT_COUNT, 0)
                .attribute(READ_CONTEXT_IMPROPER_PAIR, 0)
                .attribute(READ_CONTEXT_JITTER, 0)
                .attribute(FRAG_STRAND_BIAS, 0.5)
                .attribute(AVG_RECALIBRATED_BASE_QUAL, new int[] { 40, 40 })
                .attribute(AVG_READ_MAP_QUALITY, new int[] { 60, 60 })
                .attribute(AVG_SEQ_TECH_BASE_QUAL, 40)
                .attribute(AVG_EDGE_DISTANCE_PERC, new double[] {0.5, 0.5})
                .attribute(VCFConstants.ALLELE_FREQUENCY_KEY, 0)
                .attribute(AVG_FINAL_BASE_QUAL, 40)
                .attribute(AVG_FINAL_ALT_MAP_QUAL, 60)
                .attribute(FRAG_STRAND_BIAS, new double[] {0.5, 0.5})
                .attribute(READ_STRAND_BIAS, new double[] {0.5, 0.5})
                .attribute(VCFConstants.ALLELE_FREQUENCY_KEY, 0.5)
                .attribute(SIMPLE_ALT_COUNT, 1)
                .attribute(MIN_COORDS_COUNT, 2)
                .attribute(UMI_TYPE_COUNTS, new int[] {0, 0, 0, 0, 0, 0})
                .alleles(NO_CALL)
                .make();

        VariantReadContext readContext = buildReadContext(variant);

        if(readContext == null)
            return;

        Candidate candidate = new Candidate(VariantTier.PANEL, readContext);

        VariantContextBuilder builder = CandidateSerialisation.toContext(candidate)
                .log10PError(0)
                .genotypes(genotype)
                .filters(PASS_FILTER);

        builder.attribute(MAX_READ_EDGE_DISTANCE, 50);

        builder.attribute(TUMOR_QUALITY_PROB, 1.0);
        builder.attribute(MAP_QUAL_FACTOR, 0);

        VariantContext variantContext = builder.make();

        mWriter.add(variantContext);

        SG_LOGGER.debug("variant({}) readContext({} - {} - {}) index({})",
                variant, readContext.leftFlankStr(), readContext.coreStr(), readContext.rightFlankStr(), readContext.toString());
    }

    private VariantReadContext buildReadContext(final SimpleVariant variant)
    {
        VariantReadContextBuilder readContextBuilder = new VariantReadContextBuilder(DEFAULT_FLANK_LENGTH);

        int readFlankLength = 25;
        int refLocationStart = variant.Position - readFlankLength;
        int refLocationEnd = variant.Position + variant.Ref.length() - 1 + readFlankLength;
        String refBasesBefore = mRefGenome.getSubsequenceAt(variant.Chromosome, refLocationStart, variant.Position - 1).getBaseString();

        String refBasesAfter = mRefGenome.getSubsequenceAt(variant.Chromosome, variant.Position, refLocationEnd).getBaseString();

        ChrBaseRegion refRegion = new ChrBaseRegion(variant.Chromosome, refLocationStart, refLocationEnd);
        RefSequence refSequence = new RefSequence(refRegion, mRefGenome);

        // form synthetic read bases
        String readBases = refBasesBefore + variant.Alt + refBasesAfter.substring(variant.Ref.length());

        String cigarStr;

        if(variant.isInsert())
        {
            cigarStr = format("%dM%dI%dM", refBasesBefore.length() + 1, variant.Alt.length() - 1, refBasesAfter.length());
        }
        else if(variant.isDelete())
        {
            cigarStr = format("%dM%dD%dM", refBasesBefore.length(), variant.refLength(), refBasesAfter.length());
        }
        else
        {
            cigarStr = format("%dM", refBasesBefore.length() + variant.altLength() + refBasesAfter.length());
        }

        int varReadIndex = readFlankLength;

        byte[] baseQualities = new byte[readBases.length()];

        for(int i = 0; i < baseQualities.length; ++i)
        {
            baseQualities[i] = 40;
        }

        SAMRecord record = new SAMRecord(null);
        record.setReadName("");
        record.setReferenceName(variant.Chromosome);
        record.setAlignmentStart(refLocationStart);
        record.setCigarString(cigarStr);
        record.setReadString(readBases);
        record.setBaseQualities(baseQualities);
        record.setMappingQuality(60);
        record.setProperPairFlag(true);
        record.setReadPairedFlag(true);
        record.setAttribute(NUM_MUTATONS_ATTRIBUTE, 1);

        VariantReadContext readContext = readContextBuilder.createContext(variant, record, varReadIndex, refSequence);

        if(readContext == null || readContext.markedInvalid())
        {
            SG_LOGGER.error("variant({}) failed to build read context", variant);
            return null;
        }

        return readContext;
    }

    public static void main(final String[] args)
    {
        ConfigBuilder configBuilder = new ConfigBuilder();
        configBuilder.addConfigItem(OUTPUT_VCF_FILE, true, "Output filename");
        configBuilder.addPath(INPUT_FILE, true, "Variant TSV file");
        configBuilder.addConfigItem(SAMPLE, SAMPLE_DESC);
        configBuilder.addPath(REF_GENOME, true, REF_GENOME_CFG_DESC);
        addLoggingOptions(configBuilder);

        configBuilder.checkAndParseCommandLine(args);

        SyntheticVcfWriter syntheticVcfWriter = new SyntheticVcfWriter(configBuilder);
        syntheticVcfWriter.run();
    }
}
