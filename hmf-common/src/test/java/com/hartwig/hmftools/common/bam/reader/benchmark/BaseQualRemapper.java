package com.hartwig.hmftools.common.bam.reader.benchmark;

import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.util.Map;
import java.util.Random;

import com.hartwig.hmftools.common.utils.config.ConfigBuilder;

import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;

// Rewrites a BAM whose base quals use 4-level binning, as on NovaSeq sequencers, spreading each level over the nearby levels of
// Illumina's 8-level binning, as on earlier Illumina sequencers. Sequencers range from coarse binning to full-resolution base
// quals, and the remapped base quals sit in the middle of that range. The switch probability sets how often the level changes
// within a run of one input level, which tunes how well base quals compress. Seeded and single threaded, so the output is
// reproducible.
public class BaseQualRemapper
{
    // Maps each 4-level binned base qual to the nearby levels of the 8-level binning, with each level equally likely.
    private static final Map<Byte, byte[]> NEARBY_LEVELS = Map.of(
            (byte) 37, new byte[] { 33, 37, 40 },
            (byte) 25, new byte[] { 22, 27 },
            (byte) 11, new byte[] { 6, 15 },
            (byte) 2, new byte[] { 2 });

    public static void main(String[] args)
    {
        ConfigBuilder configBuilder = new ConfigBuilder("BaseQualRemapper");
        configBuilder.addPath("input_bam", true, "Input BAM with 4-level binned base quals");
        configBuilder.addConfigItem("output_bam", true, "Output BAM");
        configBuilder.addDecimal("switch_probability", "Chance per base of choosing a new level within a run of one input level", 0.1);
        configBuilder.addInteger("seed", "Random seed", 1);
        if(!configBuilder.parseCommandLine(args))
        {
            configBuilder.logInvalidDetails();
            throw new IllegalArgumentException("invalid base qual remapper arguments");
        }

        remap(
                new File(configBuilder.getValue("input_bam")), new File(configBuilder.getValue("output_bam")),
                configBuilder.getDecimal("switch_probability"), new Random(configBuilder.getInteger("seed")));
    }

    private static void remap(File inputBam, File outputBam, double switchProbability, Random random)
    {
        try(SamReader reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(inputBam);
                SAMFileWriter writer = new SAMFileWriterFactory()
                        .setCompressionLevel(1)
                        .makeBAMWriter(reader.getFileHeader(), true, outputBam))
        {
            for(SAMRecord record : reader)
            {
                byte[] baseQuals = record.getBaseQualities();
                if(baseQuals.length > 0)
                {
                    record.setBaseQualities(remapBaseQuals(baseQuals, switchProbability, random, record.getReadName()));
                }
                writer.addAlignment(record);
            }
        }
        catch(IOException e)
        {
            throw new UncheckedIOException("failed to read BAM: " + inputBam, e);
        }
    }

    private static byte[] remapBaseQuals(byte[] baseQuals, double switchProbability, Random random, String readName)
    {
        byte[] remapped = new byte[baseQuals.length];
        byte level = 0;
        for(int i = 0; i < baseQuals.length; ++i)
        {
            byte[] levels = NEARBY_LEVELS.get(baseQuals[i]);
            if(levels == null)
            {
                throw new IllegalArgumentException("read " + readName + " has base qual " + baseQuals[i] + " outside the 4 binned levels");
            }
            if(i == 0 || baseQuals[i] != baseQuals[i - 1] || random.nextDouble() < switchProbability)
            {
                level = levels[random.nextInt(levels.length)];
            }
            remapped[i] = level;
        }
        return remapped;
    }
}
