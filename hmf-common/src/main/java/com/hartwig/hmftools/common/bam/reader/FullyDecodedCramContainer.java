package com.hartwig.hmftools.common.bam.reader;

import java.util.List;

import htsjdk.samtools.SAMRecord;

record FullyDecodedCramContainer(
        List<SAMRecord> records
) implements DecodedCramContainer
{
}
