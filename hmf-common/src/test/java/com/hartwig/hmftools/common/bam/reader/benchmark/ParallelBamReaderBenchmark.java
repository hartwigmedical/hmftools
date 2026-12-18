package com.hartwig.hmftools.common.bam.reader.benchmark;

import static java.lang.Math.max;
import static java.lang.Math.min;
import static java.lang.String.format;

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
import java.util.EnumMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.LinkedBlockingQueue;
import java.util.concurrent.ThreadPoolExecutor;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicIntegerArray;
import java.util.concurrent.atomic.AtomicReference;
import java.util.function.Function;
import java.util.function.Supplier;
import java.util.stream.Collectors;

import com.hartwig.hmftools.common.bam.reader.ParallelBamReader;
import com.hartwig.hmftools.common.bam.reader.ReaderRequest;
import com.hartwig.hmftools.common.bam.reader.ReaderTaskProcessor;
import com.hartwig.hmftools.common.utils.config.ConfigBuilder;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;

// Measures how fast ParallelBamReader reads BAMs and CRAMs, against the per-thread htsjdk reading most tools use today.
// Each input file holds the same records in a different encoding style, such as a Redux BAM or a standard CRAM.
// Runs every selected combination of style, reader, scope and base qual use, with each pass fraction for PASSED_ONLY,
// round robin, so machine drift spreads evenly.
// Each timed read takes a number of requests from its scope's request pool, cycling through the pool in laps. The request
// count comes from a user TSV, kept in line with the input data, so each read runs long enough to time. A read uses a thread
// per task of its first lap, up to the max threads. Its tasks are all created before timing starts, and only running them
// is timed. With an evict command, each timed read starts with the input file out of the OS cache.
// Each scenario first warms up on the start of its timed requests. All scenarios of a scope warm up on the same requests,
// and the benchmark fails if styles or readers disagree on the records those select, so it doubles as a correctness check.
// Writes one TSV row per measurement, with the threads, requests, laps and cache state needed to compare rows.
// make_benchmark_data.sh builds representative inputs.
public class ParallelBamReaderBenchmark
{
    private static final Logger LOGGER = LogManager.getLogger(ParallelBamReaderBenchmark.class);

    // MAPPED and UNMAPPED are separate, since a BAM's unmapped block is one task on one thread, which would otherwise decide
    // the time of a read whenever it outlasts the mapped tasks.
    enum Scope
    {
        // Windows of the given contigs.
        MAPPED,
        // Small regions, spread evenly over the given contigs.
        SMALL_REGIONS,
        // The unmapped block.
        UNMAPPED
    }

    // Pass fractions for PASSED_ONLY. 0.01% stands for rare reads, as in Teal and Viridian.
    private static final List<Double> DEFAULT_PASS_FRACTIONS = List.of(0.0001, 0.5, 0.9);
    // ALWAYS and NEVER don't filter, so every record passes.
    private static final double NO_FILTER_PASS_FRACTION = 1.0;
    // Warm-up reads the smallest timed request count of its scope divided by this.
    private static final int WARMUP_REQUEST_DIVISOR = 4;

    record Scenario(
            String style,
            BenchmarkReader reader,
            Scope scope,
            BaseQualUse baseQualUse,
            double passFraction
    )
    {
    }

    // The threads a read used, its requests and laps, how many task runs started while the same task of another lap was
    // running, the seconds its tasks took, and the record counts of all its laps.
    record ReadResult(
            int threads,
            int requests,
            int laps,
            int lapOverlaps,
            double seconds,
            RecordCounts counts
    )
    {
    }

    // Creates the reader tasks for one selection, each task taking its processor from the factory when it runs.
    @FunctionalInterface
    private interface TaskCreator
    {
        List<? extends Runnable> createTasks(ReadSelection selection, Supplier<ReaderTaskProcessor> processorFactory);
    }

    private record BenchmarkConfig(
            Map<String, File> styleFiles,
            File refGenome,
            int maxThreads,
            File outputTsv,
            List<String> contigs,
            int rounds,
            File requestCountsTsv,
            double requestMultiplier,
            // Null for warm reads.
            @Nullable String evictCommand,
            List<BenchmarkReader> readers,
            List<Scope> scopes,
            List<BaseQualUse> baseQualUses,
            List<Double> passFractions
    )
    {
    }

    public static void main(String[] args) throws IOException
    {
        BenchmarkConfig config = parseConfig(args);
        SAMFileHeader header = readSharedHeader(config.styleFiles());
        Map<Scope, RequestPool> pools = new EnumMap<>(Scope.class);
        config.scopes().forEach(scope -> pools.put(scope, RequestPool.create(scope, header, config.contigs())));
        List<Scenario> scenarios = selectedScenarios(config);
        RequestCounts requestCounts = RequestCounts.load(config.requestCountsTsv(), config.requestMultiplier(), scenarios);

        LOGGER.info("planning reads");
        Map<Scenario, Integer> scenarioRequestCounts = new LinkedHashMap<>();
        for(Scenario scenario : scenarios)
        {
            RequestPool pool = pools.get(scenario.scope());
            int requestCount = requestCounts.requestCount(scenario, planThreads(scenario, pool, config));
            if(config.evictCommand() != null && requestCount > pool.size())
            {
                throw new IllegalArgumentException(format(
                        "%s needs %d requests, more than its pool of %d, so later laps would read cached data", scenario, requestCount,
                        pool.size()));
            }
            scenarioRequestCounts.put(scenario, requestCount);
        }

        LOGGER.info("warming up");
        Map<Scope, Integer> warmupRequestCounts = scenarios.stream()
                .collect(Collectors.toMap(Scenario::scope, scenarioRequestCounts::get, Math::min));
        Map<Scenario, RecordCounts> warmupCounts = new LinkedHashMap<>();
        for(Scenario scenario : scenarios)
        {
            int warmupRequestCount = max(1, warmupRequestCounts.get(scenario.scope()) / WARMUP_REQUEST_DIVISOR);
            warmupCounts.put(scenario, read(scenario, pools.get(scenario.scope()), warmupRequestCount, config).counts());
        }
        checkCountsAgree(warmupCounts);

        String cacheState = config.evictCommand() != null ? "COLD" : "WARM";
        try(BufferedWriter writer = Files.newBufferedWriter(config.outputTsv().toPath()))
        {
            writer.write("Style\tReader\tScope\tBaseQualUse\tPassFraction\tCacheState\tRound\tThreads\tRequests\tLaps\tLapOverlaps"
                    + "\tSeconds\tRequested\tPassed\tChecksum");
            writer.newLine();
            for(int round = 0; round < config.rounds(); ++round)
            {
                LOGGER.info("round {} of {}", round + 1, config.rounds());
                for(Scenario scenario : scenarios)
                {
                    if(config.evictCommand() != null)
                    {
                        evictFromCache(config.evictCommand(), config.styleFiles().get(scenario.style()));
                    }
                    ReadResult read = read(scenario, pools.get(scenario.scope()), scenarioRequestCounts.get(scenario), config);
                    LOGGER.info(
                            "{} threads({}) requests({}) laps({}) lapOverlaps({}) {}", scenario, read.threads(), read.requests(),
                            read.laps(), read.lapOverlaps(), format("%.3fs", read.seconds()));
                    writer.write(toTsvRow(scenario, cacheState, round, read));
                    writer.newLine();
                    writer.flush();
                }
            }
        }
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
                        for(BenchmarkReader reader : config.readers())
                        {
                            scenarios.add(new Scenario(style, reader, scope, baseQualUse, passFraction));
                        }
                    }
                }
            }
        }
        return scenarios;
    }

    // The threads a read of a full lap would use, from the tasks the reader creates for it, without running them.
    private static int planThreads(Scenario scenario, RequestPool pool, BenchmarkConfig config)
    {
        ReadSelection fullLap = pool.laps(pool.size()).get(0);
        Supplier<ReaderTaskProcessor> unusedProcessorFactory = () ->
        {
            throw new IllegalStateException("planned tasks must not run");
        };
        return withTaskCreator(
                scenario, config,
                taskCreator -> max(1, min(config.maxThreads(), taskCreator.createTasks(fullLap, unusedProcessorFactory).size())));
    }

    private static ReadResult read(Scenario scenario, RequestPool pool, int requestCount, BenchmarkConfig config)
    {
        return withTaskCreator(scenario, config, taskCreator -> readLaps(scenario, pool, requestCount, taskCreator, config.maxThreads()));
    }

    // Opens the scenario's reader for the action, and closes it after.
    private static <T> T withTaskCreator(Scenario scenario, BenchmarkConfig config, Function<TaskCreator, T> action)
    {
        File bamFile = config.styleFiles().get(scenario.style());
        switch(scenario.reader())
        {
            case PARALLEL_BAM_READER ->
            {
                try(ParallelBamReader reader = new ParallelBamReader(
                        bamFile, config.refGenome(), ValidationStringency.SILENT, CRAMReferenceRegion::new))
                {
                    return action.apply((selection, processorFactory) -> reader.createTasks(new ReaderRequest(
                            selection.regions(), selection.includeUnmapped(), scenario.baseQualUse() != BaseQualUse.NEVER,
                            processorFactory)));
                }
            }
            case HTSJDK_PER_THREAD ->
            {
                try(HtsjdkPerThreadReader reader = new HtsjdkPerThreadReader(bamFile, config.refGenome()))
                {
                    return action.apply(reader::createTasks);
                }
            }
            default -> throw new IllegalArgumentException("unknown reader: " + scenario.reader());
        }
    }

    // Creates every lap's tasks, then times running them all. Uses a thread per task of the first lap, up to the max, so that
    // threads never read the same data at once from too few tasks. Counts the task runs that start while the same task position
    // of another lap is running. A partial last lap matches the start of a full lap, except perhaps at its last task, so its
    // overlap count is close but not exact there. Fails if full laps count different records.
    private static ReadResult readLaps(Scenario scenario, RequestPool pool, int requestCount, TaskCreator taskCreator, int maxThreads)
    {
        List<ReadSelection> laps = pool.laps(requestCount);
        List<List<BenchmarkProcessor>> lapProcessors = new ArrayList<>();
        List<List<? extends Runnable>> lapTasks = new ArrayList<>();
        for(ReadSelection lap : laps)
        {
            List<BenchmarkProcessor> processors = Collections.synchronizedList(new ArrayList<>());
            lapProcessors.add(processors);
            lapTasks.add(taskCreator.createTasks(lap, processorFactory(scenario, processors)));
        }
        int firstLapTaskCount = lapTasks.get(0).size();
        int threads = max(1, min(maxThreads, firstLapTaskCount));

        AtomicIntegerArray inFlightLaps = new AtomicIntegerArray(firstLapTaskCount);
        AtomicInteger lapOverlaps = new AtomicInteger();
        List<Runnable> tasks = new ArrayList<>();
        for(List<? extends Runnable> lap : lapTasks)
        {
            if(lap.size() > firstLapTaskCount)
            {
                throw new IllegalStateException(
                        format("%s has a lap of %d tasks after a first lap of %d", scenario, lap.size(), firstLapTaskCount));
            }
            for(int position = 0; position < lap.size(); ++position)
            {
                tasks.add(countingOverlaps(lap.get(position), position, inFlightLaps, lapOverlaps));
            }
        }
        double seconds = runAll(tasks, threads);

        int fullLapCount = requestCount / pool.size();
        List<RecordCounts> distinctFullLapCounts = lapProcessors.subList(0, fullLapCount).stream()
                .map(BenchmarkProcessor::sumCounts)
                .distinct()
                .toList();
        if(distinctFullLapCounts.size() > 1)
        {
            throw new IllegalStateException(format("%s full laps read different records: %s", scenario, distinctFullLapCounts));
        }
        RecordCounts counts = BenchmarkProcessor.sumCounts(lapProcessors.stream().flatMap(List::stream).toList());
        return new ReadResult(threads, requestCount, laps.size(), lapOverlaps.get(), seconds, counts);
    }

    private static Runnable countingOverlaps(Runnable task, int position, AtomicIntegerArray inFlightLaps, AtomicInteger lapOverlaps)
    {
        return () ->
        {
            if(inFlightLaps.incrementAndGet(position) > 1)
            {
                lapOverlaps.incrementAndGet();
            }
            try
            {
                task.run();
            }
            finally
            {
                inFlightLaps.decrementAndGet(position);
            }
        };
    }

    // Runs the tasks on threads that start with every task already queued, so nothing is queued while tasks run. Returns the
    // seconds from the threads starting to the last task ending. Fails with the first task error, skipping the remaining tasks.
    private static double runAll(List<Runnable> tasks, int threads)
    {
        AtomicReference<Throwable> firstError = new AtomicReference<>();
        LinkedBlockingQueue<Runnable> queue = new LinkedBlockingQueue<>();
        for(Runnable task : tasks)
        {
            queue.add(() ->
            {
                if(firstError.get() != null)
                {
                    return;
                }
                try
                {
                    task.run();
                }
                catch(Throwable e)
                {
                    firstError.compareAndSet(null, e);
                }
            });
        }

        ThreadPoolExecutor executor = new ThreadPoolExecutor(threads, threads, 0, TimeUnit.SECONDS, queue);
        long startNanos = System.nanoTime();
        executor.prestartAllCoreThreads();
        executor.shutdown();
        try
        {
            executor.awaitTermination(Long.MAX_VALUE, TimeUnit.DAYS);
        }
        catch(InterruptedException e)
        {
            executor.shutdownNow();
            Thread.currentThread().interrupt();
            throw new IllegalStateException("interrupted while waiting for reader tasks", e);
        }
        double seconds = (System.nanoTime() - startNanos) / 1e9;
        if(firstError.get() != null)
        {
            throw new IllegalStateException("reader task failed", firstError.get());
        }
        return seconds;
    }

    private static Supplier<ReaderTaskProcessor> processorFactory(Scenario scenario, List<BenchmarkProcessor> processors)
    {
        return () ->
        {
            BenchmarkProcessor processor = new BenchmarkProcessor(scenario.baseQualUse(), scenario.passFraction());
            processors.add(processor);
            return processor;
        };
    }

    // Runs the evict command through the shell, with the input file as its first argument.
    private static void evictFromCache(String evictCommand, File bamFile)
    {
        try
        {
            Process process = new ProcessBuilder("sh", "-c", evictCommand, "sh", bamFile.getPath()).inheritIO().start();
            int exitCode = process.waitFor();
            if(exitCode != 0)
            {
                throw new IllegalStateException(format("evict command exits with %d for %s: %s", exitCode, bamFile, evictCommand));
            }
        }
        catch(IOException e)
        {
            throw new UncheckedIOException("failed to run evict command: " + evictCommand, e);
        }
        catch(InterruptedException e)
        {
            Thread.currentThread().interrupt();
            throw new IllegalStateException("interrupted while running evict command: " + evictCommand, e);
        }
    }

    // Checks that every scenario selects the same records as the others it should agree with, given that all of a scope
    // read the same requests. Styles and readers agree on everything. ALWAYS and NEVER pass the same records. Base quals only
    // change the checksum.
    private static void checkCountsAgree(Map<Scenario, RecordCounts> scenarioCounts)
    {
        List<String> mismatches = new ArrayList<>();
        mismatches.addAll(findMismatches(
                scenarioCounts, scenario -> scenario.scope(), counts -> counts.requested(), "requested"));
        mismatches.addAll(findMismatches(
                scenarioCounts, scenario -> List.of(scenario.scope(), scenario.passFraction()), counts -> counts.passed(), "passed"));
        mismatches.addAll(findMismatches(
                scenarioCounts,
                scenario -> List.of(scenario.scope(), scenario.passFraction(), scenario.baseQualUse() != BaseQualUse.NEVER),
                counts -> counts.checksum(), "checksum"));
        if(!mismatches.isEmpty())
        {
            throw new IllegalStateException("record counts disagree:\n" + String.join("\n", mismatches));
        }
    }

    private static List<String> findMismatches(
            Map<Scenario, RecordCounts> scenarioCounts, Function<Scenario, Object> groupKey, Function<RecordCounts, Long> value,
            String valueName)
    {
        Map<Object, Map<Long, List<Scenario>>> groups = scenarioCounts.entrySet().stream().collect(Collectors.groupingBy(
                entry -> groupKey.apply(entry.getKey()),
                Collectors.groupingBy(
                        entry -> value.apply(entry.getValue()),
                        Collectors.mapping(Map.Entry::getKey, Collectors.toList()))));
        return groups.entrySet().stream()
                .filter(group -> group.getValue().size() > 1)
                .map(group -> format("%s differs for %s: %s", valueName, group.getKey(), group.getValue()))
                .toList();
    }

    private static String toTsvRow(Scenario scenario, String cacheState, int round, ReadResult read)
    {
        RecordCounts counts = read.counts();
        return String.join(
                "\t",
                scenario.style(), scenario.reader().name(), scenario.scope().name(), scenario.baseQualUse().name(),
                String.valueOf(scenario.passFraction()), cacheState, String.valueOf(round), String.valueOf(read.threads()),
                String.valueOf(read.requests()), String.valueOf(read.laps()), String.valueOf(read.lapOverlaps()),
                format("%.4f", read.seconds()), String.valueOf(counts.requested()), String.valueOf(counts.passed()),
                String.valueOf(counts.checksum()));
    }

    // The styles must share contigs, so that each request selects the same records from every style.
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

    static SAMFileHeader readHeader(File bamFile)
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

    // Parses style=path pairs, keeping their order.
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
        configBuilder.addRequiredInteger("threads", "Max reader threads. Each read uses a thread per task of its first lap, up to this");
        configBuilder.addConfigItem("output_tsv", true, "Output TSV, one row per measurement");
        configBuilder.addConfigItem("contigs", true, "Comma-separated contigs the MAPPED and SMALL_REGIONS requests come from");
        configBuilder.addInteger("rounds", "Measurements per scenario", 3);
        configBuilder.addPath(
                "request_counts_tsv", true,
                "TSV of requests per thread for each scenario, with columns Style, Reader, Scope, BaseQualUse, PassFraction and"
                        + " RequestsPerThread");
        configBuilder.addDecimal("request_multiplier", "Multiplier on every scenario's request count, for other inputs or machines", 1);
        configBuilder.addConfigItem(
                "evict_command", false,
                "Shell command run before each timed read, to evict the input file, given as $1, from the OS cache."
                        + " Default warm reads");
        configBuilder.addConfigItem("readers", false, "Comma-separated readers to run", joinNames(BenchmarkReader.values()));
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
                Arrays.asList(configBuilder.getValue("contigs").split(",")),
                configBuilder.getInteger("rounds"),
                new File(configBuilder.getValue("request_counts_tsv")),
                configBuilder.getDecimal("request_multiplier"),
                configBuilder.hasValue("evict_command") ? configBuilder.getValue("evict_command") : null,
                parseList(configBuilder.getValue("readers"), BenchmarkReader::valueOf),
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
