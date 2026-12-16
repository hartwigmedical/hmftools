package com.hartwig.hmftools.common.bam.reader;

import htsjdk.samtools.SAMRecord;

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
        mThreadReaders.get().bamRecordReader().readUnmapped(record ->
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
