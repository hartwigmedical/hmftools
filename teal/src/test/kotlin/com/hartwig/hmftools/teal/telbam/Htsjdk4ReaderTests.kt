package com.hartwig.hmftools.teal.telbam

import com.hartwig.hmftools.common.bam.reader.CramContainerReaderTest
import com.hartwig.hmftools.common.bam.reader.ParallelBamReaderTest
import com.hartwig.hmftools.common.bam.reader.ReaderTaskTest
import htsjdk.samtools.SAMFileHeader
import htsjdk.samtools.cram.build.CRAMReferenceRegion
import htsjdk.samtools.cram.ref.CRAMReferenceSource

// Reruns the hmf-common BAM reader tests on Teal's htsjdk, since hmf-common is built against an older htsjdk.

class ParallelBamReaderHtsjdk4Test : ParallelBamReaderTest()
{
    override fun createRefGenomeRegion(referenceSource: CRAMReferenceSource, header: SAMFileHeader): CRAMReferenceRegion
    {
        return CRAMReferenceRegion(referenceSource, header.sequenceDictionary)
    }
}

class CramContainerReaderHtsjdk4Test : CramContainerReaderTest()
{
    override fun createRefGenomeRegion(referenceSource: CRAMReferenceSource, header: SAMFileHeader): CRAMReferenceRegion
    {
        return CRAMReferenceRegion(referenceSource, header.sequenceDictionary)
    }
}

class ReaderTaskHtsjdk4Test : ReaderTaskTest()
{
    override fun createRefGenomeRegion(referenceSource: CRAMReferenceSource, header: SAMFileHeader): CRAMReferenceRegion
    {
        return CRAMReferenceRegion(referenceSource, header.sequenceDictionary)
    }
}
