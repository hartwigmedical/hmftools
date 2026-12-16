package com.hartwig.hmftools.common.bam.reader;

import java.util.List;

import htsjdk.samtools.SAMRecord;

record FullyDecodedContainer(
        List<SAMRecord> records
) implements DecodedContainer
{
}
