package com.hartwig.hmftools.teal.bam

import htsjdk.samtools.SamReader
import htsjdk.samtools.SamReaderFactory
import htsjdk.samtools.ValidationStringency
import htsjdk.samtools.cram.ref.CRAMReferenceSource
import htsjdk.samtools.cram.ref.ReferenceSource
import java.io.Closeable
import java.io.File
import java.util.Collections

// Holds BAM/CRAM readers for each thread.
internal class ThreadReaders(
    private val bamFile: File,
    private val refGenomeFile: File?
) : Closeable
{
    private val allReaders: MutableList<Readers> = Collections.synchronizedList(ArrayList())
    private val threadLocalReaders: ThreadLocal<Readers> = ThreadLocal.withInitial {
        Readers(bamFile, refGenomeFile).also(allReaders::add)
    }

    fun get(): Readers = threadLocalReaders.get()

    override fun close()
    {
        allReaders.forEach { it.close() }
    }
}

internal class Readers(
    bamFile: File,
    refGenomeFile: File?
) : Closeable
{
    private val referenceSource: CRAMReferenceSource =
        if (refGenomeFile == null) ReferenceSource.getDefaultCRAMReferenceSource() else ReferenceSource(refGenomeFile)

    private val lazySamReader = lazy {
        SamReaderFactory.makeDefault()
            .validationStringency(ValidationStringency.LENIENT)
            .referenceSource(referenceSource)
            .open(bamFile)
    }
    private val lazyCramReader = lazy { CramContainerReader(bamFile, referenceSource) }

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
}
