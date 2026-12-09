package com.hartwig.hmftools.teal.telbam

import com.hartwig.hmftools.teal.TealUtils.openSamReader
import htsjdk.samtools.SamReader
import htsjdk.samtools.cram.ref.CRAMReferenceSource
import htsjdk.samtools.cram.ref.ReferenceSource
import java.io.Closeable
import java.io.File

class ThreadReaders(config: TelbamParams) : Closeable
{
    private val lazySamReader = lazy { openSamReader(config) }
    private val lazyCramReader = lazy { CramContainerReader(File(config.bamFile!!), createReferenceSource(config)) }

    val samReader: SamReader by lazySamReader
    val cramReader: CramContainerReader by lazyCramReader

    override fun close()
    {
        if (lazySamReader.isInitialized())
        {
            samReader.close()
        }
        if (lazyCramReader.isInitialized())
        {
            cramReader.close()
        }
    }

    private fun createReferenceSource(config: TelbamParams): CRAMReferenceSource
    {
        val refGenomeFile = config.refGenomeFile
        return if (refGenomeFile.isNullOrEmpty()) ReferenceSource.getDefaultCRAMReferenceSource() else ReferenceSource(File(refGenomeFile))
    }
}
