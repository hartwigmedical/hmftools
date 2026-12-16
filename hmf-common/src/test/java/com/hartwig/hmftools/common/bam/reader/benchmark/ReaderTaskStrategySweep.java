package com.hartwig.hmftools.common.bam.reader.benchmark;

import static java.lang.String.format;

import static com.hartwig.hmftools.common.perf.TaskExecutor.executeRunnables;
import static com.hartwig.hmftools.common.utils.config.ConfigUtils.addLoggingOptions;
import static com.hartwig.hmftools.common.utils.config.ConfigUtils.setLogLevel;

import java.io.BufferedWriter;
import java.io.File;
import java.io.IOException;
import java.lang.management.ManagementFactory;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.function.Supplier;
import java.util.stream.Stream;

import com.hartwig.hmftools.common.bam.reader.ParallelBamReader;
import com.hartwig.hmftools.common.bam.reader.ReaderRequest;
import com.hartwig.hmftools.common.bam.reader.ReaderTask;
import com.hartwig.hmftools.common.bam.reader.ReaderTaskProcessor;
import com.hartwig.hmftools.common.bam.reader.ReaderTaskStrategy;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.common.utils.config.ConfigBuilder;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;

// Measures how ParallelBamReader's task strategy affects a BAM or CRAM read, to choose it. Only the limits for the input's
// format change between variants. Too large a maximum task size leaves too few tasks to keep every thread busy, which shows
// in wall time. Too small a size, or grouping regions that are too far apart, costs work, which shows in total process CPU
// time. Reads every record without base quals. The per-thread htsjdk reader with 1 Mb partitions runs alongside as a reference.
public class ReaderTaskStrategySweep
{
    private static final Logger LOGGER = LogManager.getLogger(ReaderTaskStrategySweep.class);

    private enum Scope
    {
        // The whole of the data contigs, without the unmapped block, which is one task whatever the limits. Other contigs are
        // left out because their tasks would hold no records, unlike in a whole genome, and so overstate per-task overhead.
        MAPPED,
        // Regions far enough apart to rarely share a 16 kb BAM index window, like a gene panel.
        SMALL_REGIONS,
        // Regions several to a 16 kb BAM index window, like an Amber site list.
        DENSE_REGIONS
    }

    // A ParallelBamReader with the given task strategy, or the htsjdk reference, which has no strategy.
    private record Variant(
            BenchmarkReader reader,
            @Nullable ReaderTaskStrategy strategy
    )
    {
    }

    private record Measurement(
            Variant variant,
            Scope scope,
            int round,
            int taskCount,
            int iterations,
            double wallSeconds,
            double cpuSeconds,
            RecordCounts counts
    )
    {
    }

    private record ReadResult(
            int taskCount,
            RecordCounts counts
    )
    {
    }

    public static void main(String[] args) throws IOException
    {
        ConfigBuilder configBuilder = new ConfigBuilder("ReaderTaskStrategySweep");
        configBuilder.addPath("bam_file", true, "Coordinate-sorted, indexed BAM or CRAM");
        configBuilder.addPath("ref_genome", true, "Ref genome FASTA, indexed");
        configBuilder.addRequiredInteger("threads", "Reader threads");
        configBuilder.addConfigItem("output_tsv", true, "Output TSV, one row per measurement");
        configBuilder.addConfigItem(
                "contigs", true, "Comma-separated contigs holding the data, to read whole and place the small regions on");
        configBuilder.addInteger("small_region_count", "Number of small regions", 2000);
        configBuilder.addInteger("small_region_length", "Length of each small region", 1000);
        configBuilder.addInteger("dense_region_count", "Number of dense regions", 20_000);
        configBuilder.addInteger("dense_region_length", "Length of each dense region", 100);
        configBuilder.addInteger("seed", "Random seed for small and dense region placement", 1);
        configBuilder.addConfigItem("scopes", false, "Comma-separated scopes to measure, default all");
        configBuilder.addInteger("rounds", "Measurements per variant and scope", 2);
        configBuilder.addDecimal("min_seconds", "Minimum time per measurement, repeating the read as needed", 7);
        addLoggingOptions(configBuilder);
        if(!configBuilder.parseCommandLine(args))
        {
            configBuilder.logInvalidDetails();
            throw new IllegalArgumentException("invalid reader task strategy sweep arguments");
        }
        setLogLevel(configBuilder);

        File bamFile = new File(configBuilder.getValue("bam_file"));
        File refGenome = new File(configBuilder.getValue("ref_genome"));
        int threads = configBuilder.getInteger("threads");
        double minSeconds = configBuilder.getDecimal("min_seconds");
        int rounds = configBuilder.getInteger("rounds");
        boolean isCram = bamFile.getName().endsWith(".cram");

        SAMFileHeader header = ParallelBamReaderBenchmark.readHeader(bamFile);
        List<String> contigs = Arrays.asList(configBuilder.getValue("contigs").split(","));
        Map<Scope, List<ChrBaseRegion>> scopeRegions = Map.of(
                Scope.MAPPED, wholeContigs(header, contigs),
                Scope.SMALL_REGIONS, smallRegions(
                        header, contigs, configBuilder.getInteger("small_region_count"), configBuilder.getInteger("small_region_length"),
                        configBuilder.getInteger("seed")),
                Scope.DENSE_REGIONS, smallRegions(
                        header, contigs, configBuilder.getInteger("dense_region_count"), configBuilder.getInteger("dense_region_length"),
                        configBuilder.getInteger("seed")));
        List<Scope> scopes = configBuilder.hasValue("scopes")
                ? Arrays.stream(configBuilder.getValue("scopes").split(",")).map(Scope::valueOf).toList()
                : List.of(Scope.values());

        Map<Scope, List<Variant>> scopeVariants = new HashMap<>();
        for(Scope scope : scopes)
        {
            List<Variant> variants = new ArrayList<>();
            variants.add(new Variant(BenchmarkReader.HTSJDK_PER_THREAD, null));
            strategies(isCram, scope).forEach(strategy -> variants.add(new Variant(BenchmarkReader.PARALLEL_BAM_READER, strategy)));
            scopeVariants.put(scope, variants);
        }

        LOGGER.info("warming up");
        for(Scope scope : scopes)
        {
            scopeVariants.get(scope).forEach(variant -> readOnce(variant, scopeRegions.get(scope), bamFile, refGenome, threads));
        }

        Map<Scope, RecordCounts> scopeCounts = new HashMap<>();
        try(BufferedWriter writer = Files.newBufferedWriter(new File(configBuilder.getValue("output_tsv")).toPath()))
        {
            writer.write("Reader\tScope\tBamMaxGapBases\tBamMaxTaskBases\tCramMaxGapBytes\tCramMaxTaskBytes\tTaskCount\tRound\tIterations"
                    + "\tWallSeconds\tCpuSeconds\tRequested\tChecksum");
            writer.newLine();
            for(int round = 0; round < rounds; ++round)
            {
                for(Scope scope : scopes)
                {
                    for(Variant variant : scopeVariants.get(scope))
                    {
                        Measurement measurement = measure(
                                variant, scope, scopeRegions.get(scope), bamFile, refGenome, threads, minSeconds, round);
                        RecordCounts expected = scopeCounts.putIfAbsent(scope, measurement.counts());
                        if(expected != null && !expected.equals(measurement.counts()))
                        {
                            throw new IllegalStateException(
                                    format("%s %s counts differ: %s, %s", variant, scope, expected, measurement.counts()));
                        }
                        LOGGER.info(
                                "{} {} tasks({}) wall({}) cpu({})", variant, scope, measurement.taskCount(),
                                format("%.3fs", measurement.wallSeconds()), format("%.3fs", measurement.cpuSeconds()));
                        writer.write(toTsvRow(measurement));
                        writer.newLine();
                        writer.flush();
                    }
                }
            }
        }
        LOGGER.info("reader task strategy sweep complete");
    }

    private static List<ChrBaseRegion> wholeContigs(SAMFileHeader header, List<String> contigNames)
    {
        return RequestPool.findContigs(header, contigNames).stream()
                .map(contig -> new ChrBaseRegion(contig.getSequenceName(), 1, contig.getSequenceLength()))
                .toList();
    }

    // Spreads the regions over the contigs in proportion to contig length, one region at a random offset in each equal slot.
    // The slots keep the regions apart, so every record belongs to at most one region.
    private static List<ChrBaseRegion> smallRegions(
            SAMFileHeader header, List<String> contigNames, int regionCount, int regionLength, long seed)
    {
        List<SAMSequenceRecord> contigs = RequestPool.findContigs(header, contigNames);
        long totalLength = contigs.stream().mapToLong(SAMSequenceRecord::getSequenceLength).sum();
        Random random = new Random(seed);
        List<ChrBaseRegion> regions = new ArrayList<>();
        for(SAMSequenceRecord contig : contigs)
        {
            int contigRegionCount = (int) Math.round((double) regionCount * contig.getSequenceLength() / totalLength);
            if(contigRegionCount == 0)
            {
                continue;
            }
            int slotLength = contig.getSequenceLength() / contigRegionCount;
            if(slotLength < regionLength)
            {
                throw new IllegalArgumentException("too many small regions to fit apart on " + contig.getSequenceName());
            }
            for(int slot = 0; slot < contigRegionCount; ++slot)
            {
                int start = slot * slotLength + 1 + random.nextInt(slotLength - regionLength + 1);
                regions.add(new ChrBaseRegion(contig.getSequenceName(), start, start + regionLength - 1));
            }
        }
        return regions;
    }

    // The maximum gap only matters between separate regions, so the contiguous scope varies only the maximum task size.
    private static List<ReaderTaskStrategy> strategies(boolean isCram, Scope scope)
    {
        ReaderTaskStrategy defaults = ReaderTaskStrategy.DEFAULT;
        if(isCram)
        {
            return scope == Scope.MAPPED
                    ? Stream.of(250_000L, 1_000_000L, 2_500_000L, 10_000_000L, 50_000_000L, 250_000_000L)
                    .map(maxTaskBytes -> cramStrategy(defaults.cramMaxGapBytes(), maxTaskBytes))
                    .toList()
                    : Stream.of(0L, 250_000L, 500_000L, 1_000_000L, 2_500_000L, 10_000_000L)
                            .map(maxGapBytes -> cramStrategy(maxGapBytes, defaults.cramMaxTaskBytes()))
                            .toList();
        }
        else if(scope == Scope.MAPPED)
        {
            return Stream.of(25_000, 50_000, 100_000, 250_000, 500_000, 1_000_000, 2_500_000, 5_000_000, 10_000_000)
                    .map(maxTaskBases -> bamStrategy(defaults.bamMaxGapBases(), maxTaskBases))
                    .toList();
        }
        else
        {
            // Ranges from one query per region to every region of a task in one query.
            return Stream.of(0, 10_000, 25_000, 100_000, 1_000_000)
                    .map(maxGapBases -> bamStrategy(maxGapBases, defaults.bamMaxTaskBases()))
                    .toList();
        }
    }

    private static ReaderTaskStrategy bamStrategy(int maxGapBases, int maxTaskBases)
    {
        ReaderTaskStrategy defaults = ReaderTaskStrategy.DEFAULT;
        return new ReaderTaskStrategy(maxGapBases, maxTaskBases, defaults.cramMaxGapBytes(), defaults.cramMaxTaskBytes());
    }

    private static ReaderTaskStrategy cramStrategy(long maxGapBytes, long maxTaskBytes)
    {
        ReaderTaskStrategy defaults = ReaderTaskStrategy.DEFAULT;
        return new ReaderTaskStrategy(defaults.bamMaxGapBases(), defaults.bamMaxTaskBases(), maxGapBytes, maxTaskBytes);
    }

    private static Measurement measure(
            Variant variant, Scope scope, List<ChrBaseRegion> regions, File bamFile, File refGenome, int threads, double minSeconds,
            int round)
    {
        long startNanos = System.nanoTime();
        long startCpuNanos = processCpuNanos();
        int iterations = 0;
        ReadResult result = null;
        do
        {
            ReadResult iterationResult = readOnce(variant, regions, bamFile, refGenome, threads);
            if(result != null && !result.counts().equals(iterationResult.counts()))
            {
                throw new IllegalStateException(format("%s %s counts differ between iterations", variant, scope));
            }
            result = iterationResult;
            ++iterations;
        }
        while(System.nanoTime() - startNanos < minSeconds * 1e9);
        double wallSeconds = (System.nanoTime() - startNanos) / 1e9 / iterations;
        double cpuSeconds = (processCpuNanos() - startCpuNanos) / 1e9 / iterations;
        return new Measurement(variant, scope, round, result.taskCount(), iterations, wallSeconds, cpuSeconds, result.counts());
    }

    private static ReadResult readOnce(Variant variant, List<ChrBaseRegion> regions, File bamFile, File refGenome, int threads)
    {
        List<BenchmarkProcessor> processors = Collections.synchronizedList(new ArrayList<>());
        Supplier<ReaderTaskProcessor> processorFactory = () ->
        {
            BenchmarkProcessor processor = new BenchmarkProcessor(BaseQualUse.NEVER, 1.0);
            processors.add(processor);
            return processor;
        };

        if(variant.reader() == BenchmarkReader.HTSJDK_PER_THREAD)
        {
            try(HtsjdkPerThreadReader reader = new HtsjdkPerThreadReader(bamFile, refGenome))
            {
                if(!executeRunnables(reader.createTasks(new ReadSelection(regions, false), processorFactory), threads))
                {
                    throw new IllegalStateException("htsjdk reader tasks failed: " + bamFile);
                }
            }
            return new ReadResult(-1, BenchmarkProcessor.sumCounts(processors));
        }

        try(ParallelBamReader reader = new ParallelBamReader(
                bamFile, refGenome, ValidationStringency.SILENT, CRAMReferenceRegion::new, variant.strategy()))
        {
            List<ReaderTask> tasks = reader.createTasks(new ReaderRequest(regions, false, false, processorFactory));
            if(!executeRunnables(tasks, threads))
            {
                throw new IllegalStateException("parallel BAM reader tasks failed: " + bamFile);
            }
            return new ReadResult(tasks.size(), BenchmarkProcessor.sumCounts(processors));
        }
    }

    private static long processCpuNanos()
    {
        return ((com.sun.management.OperatingSystemMXBean) ManagementFactory.getOperatingSystemMXBean()).getProcessCpuTime();
    }

    private static String toTsvRow(Measurement measurement)
    {
        ReaderTaskStrategy strategy = measurement.variant().strategy();
        List<String> strategyFields = strategy == null
                ? List.of("NA", "NA", "NA", "NA")
                : List.of(
                        String.valueOf(strategy.bamMaxGapBases()), String.valueOf(strategy.bamMaxTaskBases()),
                        String.valueOf(strategy.cramMaxGapBytes()), String.valueOf(strategy.cramMaxTaskBytes()));
        List<String> fields = new ArrayList<>(List.of(measurement.variant().reader().name(), measurement.scope().name()));
        fields.addAll(strategyFields);
        fields.addAll(List.of(
                measurement.taskCount() < 0 ? "NA" : String.valueOf(measurement.taskCount()),
                String.valueOf(measurement.round()), String.valueOf(measurement.iterations()),
                format("%.4f", measurement.wallSeconds()), format("%.4f", measurement.cpuSeconds()),
                String.valueOf(measurement.counts().requested()), String.valueOf(measurement.counts().checksum())));
        return String.join("\t", fields);
    }
}
