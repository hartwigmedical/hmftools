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
    private val refGenomeFile: File?,
    private val validationStringency: ValidationStringency
) : Closeable
{
    private val allReaders: MutableList<Readers> = Collections.synchronizedList(ArrayList())
    private val threadLocalReaders: ThreadLocal<Readers> = ThreadLocal.withInitial {
        Readers(bamFile, refGenomeFile, validationStringency).also(allReaders::add)
    }

    fun get(): Readers = threadLocalReaders.get()

    override fun close()
    {
        allReaders.forEach { it.close() }
    }
}

internal class Readers(
    bamFile: File,
    refGenomeFile: File?,
    validationStringency: ValidationStringency
) : Closeable
{
    private val referenceSource: CRAMReferenceSource =
        if (refGenomeFile == null) ReferenceSource.getDefaultCRAMReferenceSource() else CramRefGenomeSource(refGenomeFile)

    private val lazySamReader = lazy {
        SamReaderFactory.makeDefault()
            .validationStringency(validationStringency)
            .referenceSource(referenceSource)
            .open(bamFile)
    }
    private val lazyCramReader = lazy { CramContainerReader(bamFile, referenceSource, validationStringency) }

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
        (referenceSource as? Closeable)?.close()
    }
}
