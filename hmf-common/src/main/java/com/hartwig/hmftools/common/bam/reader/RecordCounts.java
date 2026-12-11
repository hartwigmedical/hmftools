package com.hartwig.hmftools.common.bam.reader;

// Counts one task's records at each stage.
final class RecordCounts
{
    // Records the task read from file.
    long mDecoded;
    // Records that were requested by the caller (regions and/or unmapped).
    long mRequested;
    // Records that passed the filter and went to the consumer function.
    long mConsumed;
}
