package com.hartwig.hmftools.common.bam.reader;

import htsjdk.samtools.SAMRecord;

// Filters and consumes the records of one BAM reader task. It is created once per task and used only on the task's thread,
// so it may keep state for its task, such as results the filter passes to the consumer.
public interface ReaderTaskProcessor
{
    // Called once per requested record, in file order. The record may lack base quals, so the filter must not use them.
    boolean filterWithoutBaseQuals(SAMRecord record);

    // Called once per passed record, in the order the filter passed them.
    // For a CRAM this happens after the whole container is filtered.
    void consume(SAMRecord record);
}
