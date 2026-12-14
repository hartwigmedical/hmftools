package com.hartwig.hmftools.common.bam.reader.benchmark;

import static java.lang.Math.min;

import static com.hartwig.hmftools.common.perf.TaskExecutor.executeRunnables;

import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.function.Supplier;

import com.hartwig.hmftools.common.bam.reader.ReaderTaskProcessor;
import com.hartwig.hmftools.common.bam.reader.benchmark.ParallelBamReaderBenchmark.ReadSelection;
import com.hartwig.hmftools.common.region.ChrBaseRegion;

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMRecordIterator;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;

// The BAM reading pattern most hmftools tools use: each thread opens its own SamReader, with its own ref genome source,
// and runs one htsjdk query per partition. Selects the same records as ParallelBamReader: those starting in the regions,
// and the unplaced unmapped records if requested.
final class HtsjdkPerThreadReader
{
    // the usual hmftools partition size, as in Esvee prep and bam-tools
    private static final int PARTITION_SIZE = 1_000_000;

    static void read(
            File bamFile, File refGenome, ReadSelection selection, Supplier<ReaderTaskProcessor> processorFactory, int threads)
    {
        List<SamReader> allReaders = Collections.synchronizedList(new ArrayList<>());
        ThreadLocal<SamReader> threadReader = ThreadLocal.withInitial(() ->
        {
            SamReader reader = SamReaderFactory.makeDefault()
                    .validationStringency(ValidationStringency.SILENT)
                    .referenceSequence(refGenome)
                    .open(bamFile);
            allReaders.add(reader);
            return reader;
        });

        List<Runnable> tasks = new ArrayList<>();
        if(selection.includeUnmapped())
        {
            tasks.add(() -> readUnmapped(threadReader.get(), processorFactory.get()));
        }
        for(ChrBaseRegion partition : partition(selection.regions()))
        {
            tasks.add(() -> readPartition(threadReader.get(), partition, processorFactory.get()));
        }

        try
        {
            if(!executeRunnables(tasks, threads))
            {
                throw new IllegalStateException("htsjdk reader tasks failed: " + bamFile);
            }
        }
        finally
        {
            allReaders.forEach(HtsjdkPerThreadReader::close);
        }
    }

    private static List<ChrBaseRegion> partition(List<ChrBaseRegion> regions)
    {
        List<ChrBaseRegion> partitions = new ArrayList<>();
        for(ChrBaseRegion region : regions)
        {
            for(int start = region.start(); start <= region.end(); start += PARTITION_SIZE)
            {
                partitions.add(new ChrBaseRegion(region.chromosome(), start, min(start + PARTITION_SIZE - 1, region.end())));
            }
        }
        return partitions;
    }

    private static void readPartition(SamReader reader, ChrBaseRegion partition, ReaderTaskProcessor processor)
    {
        try(SAMRecordIterator records = reader.queryOverlapping(partition.chromosome(), partition.start(), partition.end()))
        {
            records.forEachRemaining(record ->
            {
                if(partition.containsPosition(record.getAlignmentStart()))
                {
                    process(record, processor);
                }
            });
        }
    }

    private static void readUnmapped(SamReader reader, ReaderTaskProcessor processor)
    {
        try(SAMRecordIterator records = reader.queryUnmapped())
        {
            records.forEachRemaining(record -> process(record, processor));
        }
    }

    private static void process(SAMRecord record, ReaderTaskProcessor processor)
    {
        if(processor.filterWithoutBaseQuals(record))
        {
            processor.consume(record);
        }
    }

    private static void close(SamReader reader)
    {
        try
        {
            reader.close();
        }
        catch(IOException e)
        {
            throw new UncheckedIOException(e);
        }
    }
}
