package com.hartwig.hmftools.teal.telbam

import com.hartwig.hmftools.common.bam.CramContainerReaderTest
import htsjdk.samtools.SAMFileHeader
import htsjdk.samtools.cram.build.CRAMReferenceRegion
import htsjdk.samtools.cram.ref.CRAMReferenceSource

// reruns the hmf-common CRAM reader tests on Teal's htsjdk, since hmf-common is built against an older htsjdk
class CramContainerReaderHtsjdk4Test : CramContainerReaderTest()
{
    override fun createReferenceRegion(referenceSource: CRAMReferenceSource, header: SAMFileHeader): CRAMReferenceRegion
    {
        return CRAMReferenceRegion(referenceSource, header.sequenceDictionary)
    }
}
