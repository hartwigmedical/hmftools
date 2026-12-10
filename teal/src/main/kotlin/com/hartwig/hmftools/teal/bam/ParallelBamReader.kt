package com.hartwig.hmftools.teal.bam

import com.hartwig.hmftools.common.bam.BamSlicer
import com.hartwig.hmftools.common.region.ChrBaseRegion
import htsjdk.samtools.*
import htsjdk.samtools.cram.CRAIEntry
import htsjdk.samtools.util.FileExtensions
import java.io.Closeable
import java.io.File

// Records that start in the regions, or are unplaced unmapped if requested. The filter may see a record twice,
// first without base quals, so it must not depend on base quals or have side effects.
data class ScanRequest(
    val regions: List<ChrBaseRegion>,
    val includeUnmapped: Boolean,
    val includeBaseQuals: Boolean,
    val filterWithoutBaseQuals: (SAMRecord) -> Boolean,
    val consumer: (SAMRecord) -> Unit)

// Generic, fast BAM/CRAM reader for parallel read.
// Splits scans of a coordinate-sorted BAM or CRAM into tasks that can run on any threads.
class ParallelBamReader(
    private val bamFile: File,
    refGenomeFile: File?,
    validationStringency: ValidationStringency
) : Closeable
{
    private val threadReaders = ThreadReaders(bamFile, refGenomeFile, validationStringency)
    val header: SAMFileHeader
    private val isCram: Boolean
    private val craiEntries: List<CRAIEntry> by lazy { readCraiEntries() }

    init
    {
        SamReaderFactory.makeDefault().validationStringency(validationStringency).open(bamFile).use { samReader ->
            header = samReader.fileHeader
            isCram = samReader.type() == SamReader.Type.CRAM_TYPE
        }
        require(header.sortOrder == SAMFileHeader.SortOrder.coordinate) { "BAM must be coordinate sorted: $bamFile" }
    }

    // Each record the request selects reaches the consumer once across all tasks.
    fun createTasks(request: ScanRequest): List<ScanTask>
    {
        val intervals = requireNotNull(BamSlicer.createIntervals(request.regions, header)) { "region contig not in BAM header: $bamFile" }
        val optimisedIntervals = QueryInterval.optimizeIntervals(intervals).toList()
        return if (isCram)
        {
            createCramTasks(craiEntries, bamFile.length(), optimisedIntervals, request, threadReaders)
        }
        else
        {
            createBamTasks(optimisedIntervals, request, threadReaders)
        }
    }

    override fun close()
    {
        threadReaders.close()
    }

    private fun readCraiEntries(): List<CRAIEntry>
    {
        val indexFile = SamFiles.findIndex(bamFile)
        require(indexFile != null && indexFile.name.endsWith(FileExtensions.CRAM_INDEX)) { "CRAM index must be a CRAI: $bamFile" }
        val craiEntries = indexFile.inputStream().use { indexStream -> CRAMCRAIIndexer.readIndex(indexStream).craiEntries }
        checkContigOrder(craiEntries)
        return craiEntries
    }

    private fun checkContigOrder(craiEntries: List<CRAIEntry>)
    {
        // CRAM reading can drop records if they are not in order of contigs as advertised by the header.
        // Usually shouldn't occur, but check it explicitly because the bug would be silent.

        fun isUnmapped(entry: CRAIEntry) = entry.sequenceId == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX
        fun orderKey(entry: CRAIEntry) = if (isUnmapped(entry)) Int.MAX_VALUE else entry.sequenceId
        fun name(entry: CRAIEntry) = if (isUnmapped(entry)) "unmapped" else header.getSequence(entry.sequenceId).sequenceName

        val (previous, next) = craiEntries.sortedBy { it.containerStartByteOffset }.zipWithNext()
            .firstOrNull { (previous, next) -> orderKey(next) < orderKey(previous) } ?: return
        throw IllegalArgumentException("CRAM contigs not in header order, ${name(next)} after ${name(previous)}: $bamFile")
    }
}
