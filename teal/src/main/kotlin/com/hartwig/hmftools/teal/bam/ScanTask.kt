package com.hartwig.hmftools.teal.bam

import htsjdk.samtools.QueryInterval
import htsjdk.samtools.SAMRecord

// Thread task which reads a section of a BAM/CRAM.
sealed interface ScanTask : Runnable

// Query the fully unmapped record block.
internal class BamUnmappedTask(private val request: ScanRequest, private val threadReaders: ThreadReaders) : ScanTask
{
    override fun run()
    {
        threadReaders.get().samReader.queryUnmapped().use { records ->
            records.forEach { record -> consumeIfPassed(record, request) }
        }
    }
}

// Query all records which start in the given genomic regions.
internal class BamIntervalsTask(
    private val intervals: List<QueryInterval>, private val request: ScanRequest, private val threadReaders: ThreadReaders) : ScanTask
{
    override fun run()
    {
        threadReaders.get().samReader.queryOverlapping(intervals.toTypedArray()).use { records ->
            records.forEach { record ->
                if (isStartInIntervals(record, intervals))
                {
                    consumeIfPassed(record, request)
                }
            }
        }
    }
}

// Query all records which in the given CRAM containers which satisfy the request. Handles mapped and unmapped records.
// Only for CRAM. Optimised for faster CRAM decode.
internal class CramContainerSpanTask(
    private val containers: List<CramContainer>, private val request: ScanRequest, private val threadReaders: ThreadReaders) : ScanTask
{
    override fun run()
    {
        val cramReader = threadReaders.get().cramReader
        for (container in containers)
        {
            val filter = { record: SAMRecord -> isRecordSelected(record, container) && request.filterWithoutBaseQuals(record) }
            if (request.includeBaseQuals)
            {
                cramReader.readFiltered(container.offset, filter, request.consumer)
            }
            else
            {
                cramReader.readWithoutBaseQuals(container.offset) { record -> if (filter(record)) request.consumer(record) }
            }
        }
    }

    private fun isRecordSelected(record: SAMRecord, container: CramContainer): Boolean
    {
        return if (record.referenceIndex == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX)
            request.includeUnmapped
        else
            isStartInIntervals(record, container.intervals)
    }
}

internal data class CramContainer(val offset: Long, val endOffset: Long, val intervals: List<QueryInterval>)

internal fun isStartInIntervals(record: SAMRecord, intervals: List<QueryInterval>): Boolean
{
    val referenceIndex = record.referenceIndex
    val start = record.alignmentStart
    val index = intervals.binarySearch { interval ->
        when
        {
            interval.referenceIndex != referenceIndex -> interval.referenceIndex.compareTo(referenceIndex)
            interval.end < start -> -1
            interval.start > start -> 1
            else -> 0
        }
    }
    return index >= 0
}

private fun consumeIfPassed(record: SAMRecord, request: ScanRequest)
{
    if (request.filterWithoutBaseQuals(record))
    {
        if (!request.includeBaseQuals)
        {
            // Null the base quals to ensure consistency with the CRAM code path.
            record.baseQualities = SAMRecord.NULL_QUALS
        }
        request.consumer(record)
    }
}
