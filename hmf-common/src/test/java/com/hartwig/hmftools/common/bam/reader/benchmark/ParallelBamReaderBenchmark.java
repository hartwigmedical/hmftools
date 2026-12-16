package com.hartwig.hmftools.common.bam.reader.benchmark;

import static java.lang.String.format;

import static com.hartwig.hmftools.common.perf.TaskExecutor.executeRunnables;
import static com.hartwig.hmftools.common.utils.config.ConfigUtils.addLoggingOptions;
import static com.hartwig.hmftools.common.utils.config.ConfigUtils.setLogLevel;

import java.io.BufferedWriter;
import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.function.Function;
import java.util.function.Supplier;
import java.util.stream.Collectors;

import com.hartwig.hmftools.common.bam.reader.ParallelBamReader;
import com.hartwig.hmftools.common.bam.reader.ReaderRequest;
import com.hartwig.hmftools.common.bam.reader.ReaderTaskProcessor;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.common.utils.config.ConfigBuilder;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;

// Measures how fast ParallelBamReader reads BAMs and CRAMs, against the per-thread htsjdk reading most tools use today.
// Each input file holds the same records in a different encoding style, such as a Redux BAM or a standard CRAM.
// Runs every selected combination of style, reader, scope and base qual use, with each pass fraction for PASSED_ONLY,
// round robin, so machine drift spreads evenly. Each measurement repeats its scenario for at least the minimum time.
// Writes one TSV row per measurement.
// Fails if styles or readers disagree on the records they select, so the benchmark doubles as a correctness check.
// make_benchmark_data.sh builds representative inputs.
public class ParallelBamReaderBenchmark
{
    private static final Logger LOGGER = LogManager.getLogger(ParallelBamReaderBenchmark.class);

    enum Reader
    {
        PARALLEL_BAM_READER,
        HTSJDK_PER_THREAD
    }

    enum Scope
    {
        // every contig in the header, and the unmapped block
        ALL,
        // many small regions, spread evenly over the given contigs
        SMALL_REGIONS,
        // the unmapped block only
        UNMAPPED
    }

    enum BaseQualUse
    {
        // every record is used, with its base quals
        ALWAYS,
        // records are filtered before base quals are decoded, and only passed records are used, with their base quals
        PASSED_ONLY,
        // every record is used, without base quals
        NEVER
    }

    // PASSED_ONLY pass fractions. 0.01% stands for rare reads, as in Teal and Viridian
    private static final List<Double> DEFAULT_PASS_FRACTIONS = List.of(0.0001, 0.5, 0.9);
    // ALWAYS and NEVER don't filter, so every record passes
    private static final double NO_FILTER_PASS_FRACTION = 1.0;

    record Scenario(String style, Reader reader, Scope scope, BaseQualUse baseQualUse, double passFraction)
    {
    }

    record ReadSelection(List<ChrBaseRegion> regions, boolean includeUnmapped)
    {
    }

    record RecordCounts(long requested, long passed, long checksum)
    {
    }

    record Measurement(Scenario scenario, int round, int iterations, double meanSeconds, RecordCounts counts)
    {
    }

    private record BenchmarkConfig(
            Map<String, File> styleFiles, File refGenome, int threads, File outputTsv, List<String> smallRegionContigs,
            int smallRegionCount, int smallRegionLength, long seed, int rounds, double minSeconds, List<Reader> readers,
            List<Scope> scopes, List<BaseQualUse> baseQualUses, List<Double> passFractions)
    {
    }

    public static void main(String[] args) throws IOException
    {
        BenchmarkConfig config = parseConfig(args);
        SAMFileHeader header = readSharedHeader(config.styleFiles());
        Map<Scope, ReadSelection> selections = Map.of(
                Scope.ALL, new ReadSelection(wholeContigs(header), true),
                Scope.SMALL_REGIONS, new ReadSelection(
                        smallRegions(
                                header, config.smallRegionContigs(), config.smallRegionCount(), config.smallRegionLength(), config.seed()),
                        false),
                Scope.UNMAPPED, new ReadSelection(List.of(), true));
        List<Scenario> scenarios = selectedScenarios(config);

        // one read per style, reader and scope warms the JIT and the page cache
        LOGGER.info("warming up");
        scenarios.stream()
                .collect(Collectors.toMap(
                        scenario -> List.of(scenario.style(), scenario.reader(), scenario.scope()), scenario -> scenario,
                        (first, second) -> first, LinkedHashMap::new))
                .values()
                .forEach(scenario -> runOnce(scenario, selections.get(scenario.scope()), config));

        List<Measurement> measurements = new ArrayList<>();
        try(BufferedWriter writer = Files.newBufferedWriter(config.outputTsv().toPath()))
        {
            writer.write("Style\tReader\tScope\tBaseQualUse\tPassFraction\tRound\tIterations\tMeanSeconds\tRequested\tPassed\tChecksum");
            writer.newLine();
            for(int round = 0; round < config.rounds(); ++round)
            {
                LOGGER.info("round {} of {}", round + 1, config.rounds());
                for(Scenario scenario : scenarios)
                {
                    Measurement measurement = measure(scenario, selections.get(scenario.scope()), config, round);
                    LOGGER.info("{} {}", scenario, format("%.3fs", measurement.meanSeconds()));
                    writer.write(toTsvRow(measurement));
                    writer.newLine();
                    writer.flush();
                    measurements.add(measurement);
                }
            }
        }
        checkCountsAgree(measurements);
        LOGGER.info("benchmark complete");
    }

    private static List<Scenario> selectedScenarios(BenchmarkConfig config)
    {
        List<Scenario> scenarios = new ArrayList<>();
        for(Scope scope : config.scopes())
        {
            for(BaseQualUse baseQualUse : config.baseQualUses())
            {
                List<Double> passFractions =
                        baseQualUse == BaseQualUse.PASSED_ONLY ? config.passFractions() : List.of(NO_FILTER_PASS_FRACTION);
                for(double passFraction : passFractions)
                {
                    for(String style : config.styleFiles().keySet())
                    {
                        for(Reader reader : config.readers())
                        {
                            scenarios.add(new Scenario(style, reader, scope, baseQualUse, passFraction));
                        }
                    }
                }
            }
        }
        return scenarios;
    }

    // Repeats the scenario until at least the minimum time has passed, and returns the mean time per read of the selection.
    private static Measurement measure(Scenario scenario, ReadSelection selection, BenchmarkConfig config, int round)
    {
        long startNanos = System.nanoTime();
        int iterations = 0;
        RecordCounts counts = null;
        do
        {
            RecordCounts iterationCounts = runOnce(scenario, selection, config);
            if(counts != null && !counts.equals(iterationCounts))
            {
                throw new IllegalStateException(format("%s counts differ between iterations: %s, %s", scenario, counts, iterationCounts));
            }
            counts = iterationCounts;
            ++iterations;
        }
        while(System.nanoTime() - startNanos < config.minSeconds() * 1e9);
        double meanSeconds = (System.nanoTime() - startNanos) / 1e9 / iterations;
        return new Measurement(scenario, round, iterations, meanSeconds, counts);
    }

    private static RecordCounts runOnce(Scenario scenario, ReadSelection selection, BenchmarkConfig config)
    {
        List<BenchmarkProcessor> processors = Collections.synchronizedList(new ArrayList<>());
        Supplier<ReaderTaskProcessor> processorFactory = () ->
        {
            BenchmarkProcessor processor = new BenchmarkProcessor(scenario.baseQualUse(), scenario.passFraction());
            processors.add(processor);
            return processor;
        };
        File bamFile = config.styleFiles().get(scenario.style());
        switch(scenario.reader())
        {
            case PARALLEL_BAM_READER ->
            {
                try(ParallelBamReader reader = new ParallelBamReader(
                        bamFile, config.refGenome(), ValidationStringency.SILENT, CRAMReferenceRegion::new))
                {
                    ReaderRequest request = new ReaderRequest(
                            selection.regions(), selection.includeUnmapped(), scenario.baseQualUse() != BaseQualUse.NEVER,
                            processorFactory);
                    if(!executeRunnables(reader.createTasks(request), config.threads()))
                    {
                        throw new IllegalStateException("parallel BAM reader tasks failed: " + bamFile);
                    }
                }
            }
            case HTSJDK_PER_THREAD -> HtsjdkPerThreadReader.read(
                    bamFile, config.refGenome(), selection, processorFactory, config.threads());
        }
        return BenchmarkProcessor.sumCounts(processors);
    }

    // Checks that every scenario selects the same records as the others it should agree with.
    // Within a scope, all request the same records. Styles and readers agree on everything. ALWAYS and NEVER pass the same
    // records. Base quals only change the checksum.
    private static void checkCountsAgree(List<Measurement> measurements)
    {
        List<String> mismatches = new ArrayList<>();
        mismatches.addAll(findMismatches(
                measurements, scenario -> scenario.scope(), counts -> counts.requested(), "requested"));
        mismatches.addAll(findMismatches(
                measurements, scenario -> List.of(scenario.scope(), scenario.passFraction()), counts -> counts.passed(), "passed"));
        mismatches.addAll(findMismatches(
                measurements, scenario -> List.of(scenario.scope(), scenario.passFraction(), scenario.baseQualUse() != BaseQualUse.NEVER),
                counts -> counts.checksum(), "checksum"));
        if(!mismatches.isEmpty())
        {
            throw new IllegalStateException("record counts disagree:\n" + String.join("\n", mismatches));
        }
    }

    private static List<String> findMismatches(
            List<Measurement> measurements, Function<Scenario, Object> groupKey, Function<RecordCounts, Long> value, String valueName)
    {
        Map<Object, Map<Long, List<Scenario>>> groups = measurements.stream().collect(Collectors.groupingBy(
                measurement -> groupKey.apply(measurement.scenario()),
                Collectors.groupingBy(
                        measurement -> value.apply(measurement.counts()),
                        Collectors.mapping(Measurement::scenario, Collectors.toList()))));
        return groups.entrySet().stream()
                .filter(group -> group.getValue().size() > 1)
                .map(group -> format("%s differs for %s: %s", valueName, group.getKey(), group.getValue()))
                .toList();
    }

    static List<ChrBaseRegion> wholeContigs(SAMFileHeader header)
    {
        return header.getSequenceDictionary().getSequences().stream()
                .map(sequence -> new ChrBaseRegion(sequence.getSequenceName(), 1, sequence.getSequenceLength()))
                .toList();
    }

    // Spreads the regions over the contigs in proportion to contig length, one region at a random offset in each equal slot.
    // The slots keep the regions apart, so every record belongs to at most one region.
    static List<ChrBaseRegion> smallRegions(
            SAMFileHeader header, List<String> contigNames, int regionCount, int regionLength, long seed)
    {
        List<SAMSequenceRecord> contigs = contigNames.stream()
                .map(contig ->
                {
                    SAMSequenceRecord sequence = header.getSequence(contig);
                    if(sequence == null)
                    {
                        throw new IllegalArgumentException("small region contig not in BAM header: " + contig);
                    }
                    return sequence;
                })
                .toList();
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

    private static String toTsvRow(Measurement measurement)
    {
        Scenario scenario = measurement.scenario();
        RecordCounts counts = measurement.counts();
        return String.join(
                "\t",
                scenario.style(), scenario.reader().name(), scenario.scope().name(), scenario.baseQualUse().name(),
                String.valueOf(scenario.passFraction()), String.valueOf(measurement.round()), String.valueOf(measurement.iterations()),
                format("%.4f", measurement.meanSeconds()), String.valueOf(counts.requested()), String.valueOf(counts.passed()),
                String.valueOf(counts.checksum()));
    }

    // The styles must share contigs, so that each scope selects the same records from every style.
    private static SAMFileHeader readSharedHeader(Map<String, File> styleFiles)
    {
        List<SAMFileHeader> headers = styleFiles.values().stream().map(ParallelBamReaderBenchmark::readHeader).toList();
        for(int i = 1; i < headers.size(); ++i)
        {
            if(!headers.get(i).getSequenceDictionary().isSameDictionary(headers.get(0).getSequenceDictionary()))
            {
                throw new IllegalArgumentException("input files have different contigs: " + styleFiles.values());
            }
        }
        return headers.get(0);
    }

    private static SAMFileHeader readHeader(File bamFile)
    {
        try(SamReader reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(bamFile))
        {
            return reader.getFileHeader();
        }
        catch(IOException e)
        {
            throw new UncheckedIOException("failed to read BAM header: " + bamFile, e);
        }
    }

    // Parses style=path pairs, keeping their order
    private static Map<String, File> parseStyleFiles(String value)
    {
        Map<String, File> styleFiles = new LinkedHashMap<>();
        for(String styleFile : value.split(","))
        {
            String[] parts = styleFile.split("=", 2);
            if(parts.length != 2 || parts[0].isEmpty() || parts[1].isEmpty())
            {
                throw new IllegalArgumentException("input file must be style=path: " + styleFile);
            }
            if(styleFiles.put(parts[0], new File(parts[1])) != null)
            {
                throw new IllegalArgumentException("duplicate style: " + parts[0]);
            }
        }
        return styleFiles;
    }

    private static BenchmarkConfig parseConfig(String[] args)
    {
        ConfigBuilder configBuilder = new ConfigBuilder("ParallelBamReaderBenchmark");
        configBuilder.addConfigItem(
                "input_files", true, "Comma-separated style=path pairs, each a coordinate-sorted, indexed BAM or CRAM of the same records");
        configBuilder.addPath("ref_genome", true, "Ref genome FASTA, indexed");
        configBuilder.addRequiredInteger("threads", "Reader threads");
        configBuilder.addConfigItem("output_tsv", true, "Output TSV, one row per measurement");
        configBuilder.addConfigItem("small_region_contigs", true, "Comma-separated contigs to place the small regions on");
        configBuilder.addInteger("small_region_count", "Number of small regions", 2000);
        configBuilder.addInteger("small_region_length", "Length of each small region", 1000);
        configBuilder.addInteger("seed", "Random seed for small region placement", 1);
        configBuilder.addInteger("rounds", "Measurements per scenario", 3);
        configBuilder.addDecimal("min_seconds", "Minimum time per measurement, repeating the scenario as needed", 7);
        configBuilder.addConfigItem("readers", false, "Comma-separated readers to run", joinNames(Reader.values()));
        configBuilder.addConfigItem("scopes", false, "Comma-separated scopes to run", joinNames(Scope.values()));
        configBuilder.addConfigItem("base_qual_uses", false, "Comma-separated base qual uses to run", joinNames(BaseQualUse.values()));
        configBuilder.addConfigItem(
                "pass_fractions", false, "Comma-separated PASSED_ONLY pass fractions",
                DEFAULT_PASS_FRACTIONS.stream().map(String::valueOf).collect(Collectors.joining(",")));
        addLoggingOptions(configBuilder);
        if(!configBuilder.parseCommandLine(args))
        {
            configBuilder.logInvalidDetails();
            throw new IllegalArgumentException("invalid benchmark arguments");
        }
        setLogLevel(configBuilder);

        return new BenchmarkConfig(
                parseStyleFiles(configBuilder.getValue("input_files")),
                new File(configBuilder.getValue("ref_genome")),
                configBuilder.getInteger("threads"),
                new File(configBuilder.getValue("output_tsv")),
                Arrays.asList(configBuilder.getValue("small_region_contigs").split(",")),
                configBuilder.getInteger("small_region_count"),
                configBuilder.getInteger("small_region_length"),
                configBuilder.getInteger("seed"),
                configBuilder.getInteger("rounds"),
                configBuilder.getDecimal("min_seconds"),
                parseList(configBuilder.getValue("readers"), Reader::valueOf),
                parseList(configBuilder.getValue("scopes"), Scope::valueOf),
                parseList(configBuilder.getValue("base_qual_uses"), BaseQualUse::valueOf),
                parseList(configBuilder.getValue("pass_fractions"), Double::valueOf));
    }

    private static String joinNames(Enum<?>[] values)
    {
        return Arrays.stream(values).map(Enum::name).collect(Collectors.joining(","));
    }

    private static <T> List<T> parseList(String value, Function<String, T> parser)
    {
        return Arrays.stream(value.split(",")).map(parser).toList();
    }
}
