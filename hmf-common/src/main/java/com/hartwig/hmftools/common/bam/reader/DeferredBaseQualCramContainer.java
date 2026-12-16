package com.hartwig.hmftools.common.bam.reader;

import java.util.List;

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.cram.structure.CRAMCompressionRecord;
import htsjdk.samtools.cram.structure.Container;

record DeferredBaseQualCramContainer(
        Container container,
        int baseQualContentId,
        List<SAMRecord> records,
        List<List<CRAMCompressionRecord>> sliceCramRecords
) implements DecodedCramContainer
{
}
