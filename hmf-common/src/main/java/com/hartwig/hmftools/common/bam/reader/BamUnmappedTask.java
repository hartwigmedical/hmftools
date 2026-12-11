package com.hartwig.hmftools.common.bam.reader;

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMRecordIterator;

// Reads the fully unmapped record block.
final class BamUnmappedTask extends ReaderTask
{
    private final ThreadReaders mThreadReaders;

    BamUnmappedTask(String description, ReaderRequest request, ThreadReaders threadReaders)
    {
        super(description, request);
        mThreadReaders = threadReaders;
    }

    @Override
    void read(ReaderTaskProcessor processor, RecordCounts counts)
    {
        try(SAMRecordIterator records = mThreadReaders.get().samReader().queryUnmapped())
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
    boolean isRequested(SAMRecord record) { return true; }
}
