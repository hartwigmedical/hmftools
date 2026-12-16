package com.hartwig.hmftools.common.bam.reader;

import java.util.List;

import htsjdk.samtools.SAMRecord;

sealed interface DecodedCramContainer permits FullyDecodedCramContainer, DeferredBaseQualCramContainer
{
    List<SAMRecord> records();
}
