package com.hartwig.hmftools.tars.liftback;

import static java.lang.String.format;

import static com.hartwig.hmftools.tars.common.TarsConstants.TARS_LOGGER;

import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Iterator;
import java.util.List;
import java.util.concurrent.BlockingQueue;
import java.util.concurrent.Callable;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.TimeoutException;
import java.util.concurrent.atomic.LongAdder;

import com.hartwig.hmftools.common.utils.MemoryCalcs;
import com.hartwig.hmftools.tars.liftback.BamShardSplitter.ShardRange;
import com.hartwig.hmftools.tars.liftback.BamShardSplitter.ShardRecordIterator;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;

// Reads the input BAMs one after another and queues chunks of whole read-name groups for the LiftBackWorkers.
//   - each BAM is split into shards (BamShardSplitter), each read on its own thread
//   - a shard that fails to read fails the producer, so no reads are silently lost
//   - after the last chunk, each worker gets END_OF_STREAM
public class ShardedChunkProducer extends Thread
{
    public static final List<SAMRecord> END_OF_STREAM = Collections.unmodifiableList(new ArrayList<>());

    private static final long PROGRESS_INTERVAL_MS = 15_000;

    private final List<String> mInputBams;
    private final BlockingQueue<List<SAMRecord>> mQueue;
    private final int mWorkerCount;
    private final int mChunkTargetReads;
    private final int mShardCount;

    private int mPeakMemoryMb;

    public ShardedChunkProducer(
            final List<String> inputBams, final BlockingQueue<List<SAMRecord>> queue,
            final int workerCount, final int chunkTargetReads, final int shardCount)
    {
        mInputBams = inputBams;
        mQueue = queue;
        mWorkerCount = workerCount;
        mChunkTargetReads = chunkTargetReads;
        mShardCount = shardCount;
    }

    @Override
    public void run()
    {
        try
        {
            LongAdder readsCounter = new LongAdder();
            long totalBytes = mInputBams.stream().mapToLong(inputBam -> new File(inputBam).length()).sum();
            long completedBytes = 0;

            for(String inputBam : mInputBams)
            {
                File bam = new File(inputBam);
                readInput(bam, readsCounter, completedBytes, totalBytes);
                completedBytes += bam.length();
            }

            mPeakMemoryMb = Math.max(mPeakMemoryMb, MemoryCalcs.calcMemoryUsage());

            TARS_LOGGER.info(
                    "liftback read {} reads from {} input BAM(s), peak memory({}mb)",
                    readsCounter.sum(), mInputBams.size(), mPeakMemoryMb);

            for(int i = 0; i < mWorkerCount; ++i)
            {
                mQueue.put(END_OF_STREAM);
            }
        }
        catch(IOException e)
        {
            throw new UncheckedIOException(e);
        }
        catch(InterruptedException e)
        {
            throw new RuntimeException(e);
        }
    }

    private void readInput(
            final File bam, final LongAdder readsCounter, final long completedBytes, final long totalBytes)
            throws IOException, InterruptedException
    {
        SAMFileHeader header = readHeader(bam);
        List<ShardRange> ranges = BamShardSplitter.computeSplits(bam, header, mShardCount);
        TARS_LOGGER.info("liftback reading {} across {} shard(s)", bam.getName(), ranges.size());

        List<ShardReader> readers = new ArrayList<>();
        for(ShardRange range : ranges)
        {
            readers.add(new ShardReader(new ShardRecordIterator(bam, header, range), readsCounter));
        }

        ExecutorService executor = Executors.newFixedThreadPool(readers.size());
        try
        {
            List<Future<Void>> results = new ArrayList<>();
            for(ShardReader reader : readers)
            {
                results.add(executor.submit(reader));
            }

            for(Future<Void> result : results)
            {
                awaitShard(result, bam, readers, completedBytes, totalBytes, readsCounter);
            }
        }
        finally
        {
            executor.shutdownNow();
        }
    }

    private void awaitShard(
            final Future<Void> result, final File bam, final List<ShardReader> readers, final long completedBytes,
            final long totalBytes, final LongAdder readsCounter)
            throws InterruptedException
    {
        while(true)
        {
            try
            {
                result.get(PROGRESS_INTERVAL_MS, TimeUnit.MILLISECONDS);
                return;
            }
            catch(TimeoutException e)
            {
                logProgress(readers, completedBytes, totalBytes, readsCounter);
            }
            catch(ExecutionException e)
            {
                throw new IllegalStateException(format("failed to read a shard of %s", bam.getName()), e.getCause());
            }
        }
    }

    private static SAMFileHeader readHeader(final File bam) throws IOException
    {
        try(SamReader reader = SamReaderFactory.makeDefault()
                .validationStringency(ValidationStringency.SILENT)
                .open(bam))
        {
            return reader.getFileHeader();
        }
    }

    static void streamChunks(
            final Iterator<SAMRecord> iter, final int targetReads,
            final BlockingQueue<List<SAMRecord>> queue, final LongAdder readsCounter)
            throws InterruptedException
    {
        List<SAMRecord> chunk = new ArrayList<>(targetReads);
        String currentName = null;

        while(iter.hasNext())
        {
            SAMRecord record = iter.next();
            String name = record.getReadName();

            if(currentName != null && !name.equals(currentName) && chunk.size() >= targetReads)
            {
                readsCounter.add(chunk.size());
                queue.put(chunk);
                chunk = new ArrayList<>(targetReads);
            }

            chunk.add(record);
            currentName = name;
        }

        if(!chunk.isEmpty())
        {
            readsCounter.add(chunk.size());
            queue.put(chunk);
        }
    }

    private void logProgress(
            final List<ShardReader> readers, final long completedBytes, final long totalBytes, final LongAdder readsCounter)
    {
        long consumed = completedBytes;
        for(ShardReader reader : readers)
        {
            consumed += reader.consumedBytes();
        }

        int percent = (int) Math.min(100, consumed * 100 / totalBytes);
        int memoryMb = MemoryCalcs.calcMemoryUsage();
        mPeakMemoryMb = Math.max(mPeakMemoryMb, memoryMb);

        TARS_LOGGER.info("liftback processed {} reads ({}% of input) memory({}mb)", readsCounter.sum(), percent, memoryMb);
    }

    private class ShardReader implements Callable<Void>
    {
        private final ShardRecordIterator mIterator;
        private final LongAdder mReadsCounter;

        ShardReader(final ShardRecordIterator iterator, final LongAdder readsCounter)
        {
            mIterator = iterator;
            mReadsCounter = readsCounter;
        }

        long consumedBytes() { return mIterator.consumedBytes(); }

        @Override
        public Void call() throws IOException, InterruptedException
        {
            try(ShardRecordIterator iterator = mIterator)
            {
                streamChunks(iterator, mChunkTargetReads, mQueue, mReadsCounter);
            }
            return null;
        }
    }
}
