package com.hartwig.hmftools.common.bam.reader.benchmark;

import static java.lang.Math.min;

import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.function.Supplier;

import com.hartwig.hmftools.common.bam.reader.ReaderTaskProcessor;
import com.hartwig.hmftools.common.region.ChrBaseRegion;

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMRecordIterator;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;

// Reads BAMs the way most hmftools tools do. Each thread opens its own SamReader, with its own ref genome source, and runs
// one htsjdk query per partition. It selects the same records as ParallelBamReader. These are the records starting in the
// regions, plus the unplaced unmapped records if requested. Closing it closes every thread's SamReader.
final class HtsjdkPerThreadReader implements AutoCloseable
{
    // The usual hmftools partition size, as in Esvee prep and bam-tools.
    private static final int PARTITION_SIZE = 1_000_000;

    private final List<SamReader> mAllReaders = Collections.synchronizedList(new ArrayList<>());
    private final ThreadLocal<SamReader> mThreadReader;

    HtsjdkPerThreadReader(File bamFile, File refGenome)
    {
        mThreadReader = ThreadLocal.withInitial(() ->
        {
            SamReader reader = SamReaderFactory.makeDefault()
                    .validationStringency(ValidationStringency.SILENT)
                    .referenceSequence(refGenome)
                    .open(bamFile);
            mAllReaders.add(reader);
            return reader;
        });
    }

    List<Runnable> createTasks(ReadSelection selection, Supplier<ReaderTaskProcessor> processorFactory)
    {
        List<Runnable> tasks = new ArrayList<>();
        if(selection.includeUnmapped())
        {
            tasks.add(() -> readUnmapped(mThreadReader.get(), processorFactory.get()));
        }
        for(ChrBaseRegion partition : partition(selection.regions()))
        {
            tasks.add(() -> readPartition(mThreadReader.get(), partition, processorFactory.get()));
        }
        return tasks;
    }

    @Override
    public void close()
    {
        mAllReaders.forEach(HtsjdkPerThreadReader::closeReader);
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

    private static void closeReader(SamReader reader)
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
