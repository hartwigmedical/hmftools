package com.hartwig.hmftools.teal.bam

import htsjdk.samtools.SAMSequenceRecord
import htsjdk.samtools.cram.ref.CRAMReferenceSource
import htsjdk.samtools.reference.IndexedFastaSequenceFile
import htsjdk.samtools.util.StringUtil
import java.io.Closeable
import java.io.File

// Supplies ref genome bases for CRAM decoding by reading only the requested region from the indexed FASTA.
// Purely a performance optimisation. htsjdk's ReferenceSource loads and caches whole contigs, which is slow and
// memory heavy with one instance per reader thread. Not thread safe, so each reader thread holds its own instance.
internal class CramRefGenomeSource(
    refGenomeFile: File
) : CRAMReferenceSource, Closeable
{
    private val refGenome = IndexedFastaSequenceFile(refGenomeFile)

    override fun getReferenceBases(sequenceRecord: SAMSequenceRecord, tryNameVariants: Boolean): ByteArray
    {
        return getReferenceBasesByRegion(sequenceRecord, 0, sequenceRecord.sequenceLength)
    }

    override fun getReferenceBasesByRegion(sequenceRecord: SAMSequenceRecord, zeroBasedStart: Int, requestedRegionLength: Int): ByteArray
    {
        require(zeroBasedStart >= 0 && zeroBasedStart < sequenceRecord.sequenceLength) {
            "region start $zeroBasedStart outside ${sequenceRecord.sequenceName}"
        }
        val end = minOf(zeroBasedStart.toLong() + requestedRegionLength, sequenceRecord.sequenceLength.toLong())
        val bases = refGenome.getSubsequenceAt(sequenceRecord.sequenceName, zeroBasedStart + 1L, end).bases
        for (i in bases.indices)
        {
            bases[i] = StringUtil.toUpperCase(bases[i])
        }
        return bases
    }

    override fun close()
    {
        refGenome.close()
    }
}
