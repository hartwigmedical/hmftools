package com.hartwig.hmftools.common.bam.reader;

import java.util.List;

import htsjdk.samtools.SAMRecord;

sealed interface DecodedContainer permits FullyDecodedContainer, DeferredBaseQualContainer
{
    List<SAMRecord> records();
}
