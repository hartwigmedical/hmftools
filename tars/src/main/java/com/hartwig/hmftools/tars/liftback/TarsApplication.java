package com.hartwig.hmftools.tars.liftback;

import static com.hartwig.hmftools.common.perf.PerformanceCounter.runTimeMinsStr;
import static com.hartwig.hmftools.common.perf.TaskExecutor.runThreadTasks;
import static com.hartwig.hmftools.common.perf.TaskExecutor.setDefaultThreadExceptionHandler;
import static com.hartwig.hmftools.common.utils.file.FileDelimiters.TSV_DELIM;
import static com.hartwig.hmftools.common.utils.file.FileDelimiters.TSV_EXTENSION;
import static com.hartwig.hmftools.common.utils.file.FileWriterUtils.createBufferedWriter;
import static com.hartwig.hmftools.tars.common.TarsConstants.APP_NAME;
import static com.hartwig.hmftools.tars.common.TarsConstants.TARS_LOGGER;
import static com.hartwig.hmftools.tars.common.TarsConstants.TRANSCRIPT_CONTIG_SUFFIX;

import java.io.BufferedWriter;
import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.TreeSet;
import java.util.concurrent.ArrayBlockingQueue;
import java.util.concurrent.BlockingQueue;
import java.util.stream.Collectors;

import com.hartwig.hmftools.common.bamops.BamMerger;
import com.hartwig.hmftools.common.bamops.BamOperations;
import com.hartwig.hmftools.common.bamops.BamToolName;
import com.hartwig.hmftools.common.utils.config.ConfigBuilder;
import com.hartwig.hmftools.tars.common.ContigEntry;
import com.hartwig.hmftools.tars.common.ContigSidecar;
import com.hartwig.hmftools.tars.liftback.translate.AlignmentLifter;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;

// Lifts a BAM aligned to genome plus transcript contigs back onto the genome, see README What a read goes through.
//   - checks the input BAMs against each other and against the sidecar
//   - worker threads lift chunks of whole reads, each into its own shard BAM
//   - writes the summary, then concatenates, sorts and indexes the shards into the final BAM
public class TarsApplication
{
    // read streaming: reads per chunk, queued chunks per worker, max parallel BAM readers
    private static final int CHUNK_TARGET_READS = 5000;
    private static final int CHUNK_QUEUE_DEPTH_PER_THREAD = 2;
    private static final int READER_SHARD_CAP = 8;

    private final TarsConfig mConfig;

    public TarsApplication(final ConfigBuilder configBuilder)
    {
        mConfig = new TarsConfig(configBuilder);
    }

    public void run()
    {
        TARS_LOGGER.info("starting TarsApplication");

        long startTimeMs = System.currentTimeMillis();

        SAMFileHeader inputHeader = BamMerger.buildCombinedHeader(mConfig.InputBams, mConfig.RefGenomeFile);
        LiftBackResources resources = buildResources(inputHeader);

        List<String> shardBams = new ArrayList<>();
        for(int i = 0; i < mConfig.Threads; ++i)
        {
            shardBams.add(mConfig.formBamFilename("shard_" + i));
        }

        LiftBackStats counts = runReadChunkStream(resources, buildOutputHeader(inputHeader), shardBams);

        writeSummary(counts);

        TARS_LOGGER.info("liftback processing complete, mins({}); concatenating + sorting shards", runTimeMinsStr(startTimeMs));

        writeOutputBam(shardBams);

        TARS_LOGGER.info("TarsApplication complete, mins({})", runTimeMinsStr(startTimeMs));
    }

    private LiftBackResources buildResources(final SAMFileHeader inputHeader)
    {
        List<ContigEntry> contigEntries = ContigSidecar.read(mConfig.ContigSidecarFile);

        // skip single-exon and N-masked transcripts, they have no contig to lift against
        List<ContigEntry> liftEntries = contigEntries.stream()
                .filter(entry -> entry.contigRegion() != null).collect(Collectors.toList());

        validateSequenceDictionaries(inputHeader);
        validateBamAgainstSidecar(inputHeader, liftEntries);

        EnsemblAnnotationIndex annotationIndex = EnsemblAnnotationIndex.fromContigEntries(contigEntries);

        AlignmentLifter alignmentLifter = new AlignmentLifter(liftEntries);

        ExcludedRegions excludedRegions = null;
        if(mConfig.RnaUnmapRegionsFile != null)
        {
            excludedRegions = ExcludedRegions.load(mConfig.RnaUnmapRegionsFile);
            TARS_LOGGER.info("loaded excluded regions from {}", mConfig.RnaUnmapRegionsFile);
        }

        return new LiftBackResources(
                alignmentLifter, annotationIndex, mConfig.RefGenomeFile,
                mConfig.SuppImpliedMinIntronLength, mConfig.SuppImpliedMaxIntronLength, excludedRegions);
    }

    private void validateSequenceDictionaries(final SAMFileHeader inputHeader)
    {
        SAMSequenceDictionary dictionary = inputHeader.getSequenceDictionary();
        for(String inputBam : mConfig.InputBams.subList(1, mConfig.InputBams.size()))
        {
            try(SamReader reader = SamReaderFactory.makeDefault()
                    .validationStringency(ValidationStringency.SILENT)
                    .open(new File(inputBam)))
            {
                if(!reader.getFileHeader().getSequenceDictionary().isSameDictionary(dictionary))
                {
                    throw new IllegalStateException(String.format(
                            "input BAM %s @SQ differs from %s", inputBam, mConfig.InputBams.get(0)));
                }
            }
            catch(IOException e)
            {
                throw new UncheckedIOException(e);
            }
        }
    }

    private void validateBamAgainstSidecar(final SAMFileHeader inputHeader, final List<ContigEntry> liftEntries)
    {
        Set<String> sidecarContigs = new HashSet<>();
        for(ContigEntry entry : liftEntries)
        {
            sidecarContigs.add(entry.contigRegion().Chromosome);
        }

        Set<String> missing = new TreeSet<>();
        for(SAMSequenceRecord sequenceRecord : inputHeader.getSequenceDictionary().getSequences())
        {
            String name = sequenceRecord.getSequenceName();
            if(name.endsWith(TRANSCRIPT_CONTIG_SUFFIX) && !sidecarContigs.contains(name))
            {
                missing.add(name);
            }
        }

        if(missing.isEmpty())
        {
            return;
        }

        throw new IllegalStateException(String.format(
                "BAM/sidecar mismatch: %d transcript contig(s) in BAM @SQ are absent from sidecar %s - first few: %s",
                missing.size(), mConfig.ContigSidecarFile,
                missing.stream().limit(5).collect(Collectors.joining(","))));
    }

    private LiftBackStats runReadChunkStream(
            final LiftBackResources resources, final SAMFileHeader outputHeader, final List<String> shardBams)
    {
        int workerCount = shardBams.size();
        BlockingQueue<List<SAMRecord>> chunkQueue = new ArrayBlockingQueue<>(workerCount * CHUNK_QUEUE_DEPTH_PER_THREAD);

        int shardCount = Math.min(workerCount, READER_SHARD_CAP);
        ShardedChunkProducer producer = new ShardedChunkProducer(
                mConfig.InputBams, chunkQueue, workerCount, CHUNK_TARGET_READS, shardCount);

        List<LiftBackWorker> workers = new ArrayList<>();
        List<Thread> threadTasks = new ArrayList<>();
        threadTasks.add(producer);

        for(String shardBam : shardBams)
        {
            LiftBackWorker worker = new LiftBackWorker(chunkQueue, resources, outputHeader, shardBam);
            workers.add(worker);
            threadTasks.add(worker);
        }

        runThreadTasks(threadTasks);

        LiftBackStats counts = new LiftBackStats();
        for(LiftBackWorker worker : workers)
        {
            counts.add(worker.stats());
        }

        TARS_LOGGER.info(
                "processed {} records, {} mapped primaries, {} failed to lift ({}%)",
                counts.RecordsSeen, counts.MappedPrimaries, counts.LiftFailed,
                String.format("%.2f", 100.0 * counts.LiftFailed / counts.MappedPrimaries));
        return counts;
    }

    // drop the _tx contigs from @SQ, the lifted BAM is genome only
    private static SAMFileHeader buildOutputHeader(final SAMFileHeader inputHeader)
    {
        SAMFileHeader header = inputHeader.clone();
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);

        List<SAMSequenceRecord> kept = new ArrayList<>();
        int dropped = 0;
        for(SAMSequenceRecord sequenceRecord : header.getSequenceDictionary().getSequences())
        {
            if(sequenceRecord.getSequenceName().endsWith(TRANSCRIPT_CONTIG_SUFFIX))
            {
                ++dropped;
            }
            else
            {
                kept.add(sequenceRecord);
            }
        }

        header.setSequenceDictionary(new SAMSequenceDictionary(kept));
        TARS_LOGGER.info("dropped {} transcript contig @SQ entries from output header", dropped);
        return header;
    }

    private void writeSummary(final LiftBackStats counts)
    {
        String filename = mConfig.filePrefix() + ".summary" + TSV_EXTENSION;

        try(BufferedWriter writer = createBufferedWriter(filename))
        {
            writer.write(String.join(TSV_DELIM, "Metric", "Value", "Pct", "Basis"));
            writer.newLine();

            writeTotal(writer, "records_total", counts.RecordsSeen);
            writeTotal(writer, "mapped_primaries", counts.MappedPrimaries);

            writeMetric(writer, "lift_failed", counts.LiftFailed, "mapped_primaries", counts.MappedPrimaries);
            writeMetric(writer, "unmapped_excluded_region", counts.UnmappedExcludedRegion, "mapped_primaries", counts.MappedPrimaries);
            writeMetric(writer, "unmapped_over_cap", counts.UnmappedOverCap, "mapped_primaries", counts.MappedPrimaries);
            writeMetric(
                    writer, "unmapped_low_alignment_score", counts.UnmappedLowAlignmentScore, "mapped_primaries",
                    counts.MappedPrimaries);

            TARS_LOGGER.info("wrote summary to {}", filename);
        }
        catch(IOException e)
        {
            TARS_LOGGER.error("failed to write summary {}: {}", filename, e.toString());
        }
    }

    private static void writeTotal(final BufferedWriter writer, final String metric, final long value) throws IOException
    {
        writer.write(String.join(TSV_DELIM, metric, String.valueOf(value), "", ""));
        writer.newLine();
    }

    private static void writeMetric(
            final BufferedWriter writer, final String metric, final long value, final String basisName, final long basis)
            throws IOException
    {
        String pct = basis > 0 ? String.format("%.4f", 100.0 * value / basis) : "";
        writer.write(String.join(TSV_DELIM, metric, String.valueOf(value), pct, basisName));
        writer.newLine();
    }

    private void writeOutputBam(final List<String> shardBams)
    {
        BamToolName toolName = BamToolName.SAMTOOLS;
        String unsortedBam = mConfig.formBamFilename("unsorted");
        String sortedBam = mConfig.formBamFilename(null);

        TARS_LOGGER.info("concatenating {} liftback shards via {}", shardBams.size(), toolName);
        if(!BamOperations.concatenateBams(toolName, mConfig.BamToolPath, unsortedBam, shardBams, 1))
        {
            throw new IllegalStateException("failed to concatenate liftback BAM shards");
        }

        TARS_LOGGER.info("sorting BAM via {}: {}", toolName, sortedBam);
        if(!BamOperations.sortBam(toolName, mConfig.BamToolPath, unsortedBam, sortedBam, mConfig.Threads))
        {
            throw new IllegalStateException("failed to sort lifted BAM");
        }

        if(!BamOperations.indexBam(toolName, mConfig.BamToolPath, sortedBam, mConfig.Threads))
        {
            throw new IllegalStateException("failed to index lifted BAM");
        }

        deleteIntermediateFiles(unsortedBam, shardBams);
    }

    private static void deleteIntermediateFiles(final String unsortedBam, final List<String> shardBams)
    {
        try
        {
            Files.deleteIfExists(Paths.get(unsortedBam));
            for(String shardBam : shardBams)
            {
                Files.deleteIfExists(Paths.get(shardBam));
            }
        }
        catch(IOException e)
        {
            TARS_LOGGER.warn("could not delete intermediate files: {}", e.toString());
        }
    }

    public static void main(final String[] args)
    {
        setDefaultThreadExceptionHandler();

        ConfigBuilder configBuilder = new ConfigBuilder(APP_NAME);
        TarsConfig.registerConfig(configBuilder);
        configBuilder.checkAndParseCommandLine(args);

        try
        {
            TarsApplication application = new TarsApplication(configBuilder);
            application.run();
        }
        catch(RuntimeException e)
        {
            TARS_LOGGER.error("Runtime error", e);
            System.exit(1);
        }
    }
}
