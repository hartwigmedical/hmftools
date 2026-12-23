package com.hartwig.hmftools.common.bam.reader;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.SAMRecord;

// Reads the unplaced unmapped records between two split points.
final class BamUnmappedTask extends ReaderTask
{
    private final ThreadReaders mThreadReaders;
    @Nullable
    private final Long mSplitStartFileOffset;
    @Nullable
    private final Long mSplitEndFileOffset;

    BamUnmappedTask(
            String description, ReaderRequest request, ThreadReaders threadReaders, @Nullable Long splitStartFileOffset,
            @Nullable Long splitEndFileOffset)
    {
        super(description, request);
        mThreadReaders = threadReaders;
        mSplitStartFileOffset = splitStartFileOffset;
        mSplitEndFileOffset = splitEndFileOffset;
    }

    @Override
    void read(ReaderTaskProcessor processor, RecordCounts counts)
    {
        mThreadReaders.get().bamRecordReader().readUnmapped(
                mSplitStartFileOffset, mSplitEndFileOffset, record ->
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
