package com.hartwig.hmftools.common.bam.reader;

import java.util.List;

import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMRecord;

// Reads all records which start in the given genomic regions.
final class BamIntervalsTask extends ReaderTask
{
    private final List<QueryInterval> mIntervals;
    private final ThreadReaders mThreadReaders;

    BamIntervalsTask(List<QueryInterval> intervals, String description, ReaderRequest request, ThreadReaders threadReaders)
    {
        super(description, request);
        mIntervals = intervals;
        mThreadReaders = threadReaders;
    }

    @Override
    void read(ReaderTaskProcessor processor, RecordCounts counts)
    {
        mThreadReaders.get().bamRecordReader().readIntervals(
                mIntervals, record ->
                {
                    if(shouldConsume(record, processor, counts))
                    {
                        consume(record, processor);
                    }
                });
    }

    @Override
    boolean isRequested(SAMRecord record) { return true; }
}
