package com.hartwig.hmftools.common.bam.reader;

import java.util.List;

import htsjdk.samtools.QueryInterval;

record CramContainer(
        long offset,
        long endOffset,
        List<QueryInterval> intervals
)
{
}
