package com.hartwig.hmftools.common.bam.reader;

import static com.hartwig.hmftools.common.bam.reader.ReaderTasks.isStartInIntervals;

import java.util.List;

import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMRecordIterator;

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
        QueryInterval[] queryIntervals = mIntervals.toArray(QueryInterval[]::new);
        try(SAMRecordIterator records = mThreadReaders.get().samReader().queryOverlapping(queryIntervals))
        {
            records.forEachRemaining(record ->
            {
                if(shouldConsume(record, processor, counts))
                {
                    consume(record, processor);
                }
            });
        }
    }

    @Override
    boolean isRequested(SAMRecord record) { return isStartInIntervals(record, mIntervals); }
}
