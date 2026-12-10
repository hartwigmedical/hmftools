package com.hartwig.hmftools.teal.bam

import com.hartwig.hmftools.common.bam.BamSlicer
import com.hartwig.hmftools.common.region.ChrBaseRegion
import htsjdk.samtools.*
import htsjdk.samtools.cram.CRAIEntry
import htsjdk.samtools.util.FileExtensions
import java.io.Closeable
import java.io.File

// Records that start in the regions, or are unplaced unmapped if requested.
data class ScanRequest(
    val regions: List<ChrBaseRegion>,
    val includeUnmapped: Boolean,
    val includeBaseQuals: Boolean,
    // Called once per BAM reader task. Each task runs on one thread.
    val createProcessor: () -> RecordProcessor)

// Filters and consumes the records of one BAM reader task. It is created once per task and used only on the task's thread,
// so it may keep state for its task, such as results the filter passes to the consumer.
interface RecordProcessor
{
    // Called once per requested record, in file order. The record may lack base quals, so the filter must not use them.
    fun filterWithoutBaseQuals(record: SAMRecord): Boolean

    // Called once per passed record, in the order the filter passed them.
    // For a CRAM this happens after the whole container is filtered.
    fun consume(record: SAMRecord)
}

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
            createCramTasks(craiEntries, bamFile.length(), optimisedIntervals, header.sequenceDictionary, request, threadReaders)
        }
        else
        {
            createBamTasks(optimisedIntervals, header.sequenceDictionary, request, threadReaders)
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
        return indexFile.inputStream().use { indexStream -> CRAMCRAIIndexer.readIndex(indexStream).craiEntries }
    }
}
