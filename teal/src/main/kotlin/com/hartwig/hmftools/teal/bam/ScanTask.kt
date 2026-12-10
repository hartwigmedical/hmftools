package com.hartwig.hmftools.teal.bam

import com.hartwig.hmftools.common.perf.PerformanceCounter.secondsSinceNow
import htsjdk.samtools.QueryInterval
import htsjdk.samtools.SAMRecord
import org.apache.logging.log4j.LogManager

// Thread task which reads a section of a BAM/CRAM.
sealed class ScanTask(
    private val description: String,
    protected val request: ScanRequest
) : Runnable
{
    final override fun run()
    {
        val startTimeMs = System.currentTimeMillis()
        val counts = RecordCounts()
        read(request.createProcessor(), counts)
        // Logging these numbers are particularly helpful for performance debugging.
        logger.debug(
            "BAM reader task({}) decoded({}) requested({}) consumed({}) in {}s",
            description, counts.decoded, counts.requested, counts.consumed, String.format("%.1f", secondsSinceNow(startTimeMs)))
    }

    internal abstract fun read(processor: RecordProcessor, counts: RecordCounts)

    protected abstract fun isRequested(record: SAMRecord): Boolean

    // Determines if the record should go to the consumer function. Also counts the records.
    internal fun shouldConsume(record: SAMRecord, processor: RecordProcessor, counts: RecordCounts): Boolean
    {
        ++counts.decoded
        if (!isRequested(record))
        {
            return false
        }
        ++counts.requested
        if (!processor.filterWithoutBaseQuals(record))
        {
            return false
        }
        ++counts.consumed
        return true
    }

    protected fun consume(record: SAMRecord, processor: RecordProcessor)
    {
        if (!request.includeBaseQuals)
        {
            // Null the base quals to ensure consistency with the CRAM code path.
            record.baseQualities = SAMRecord.NULL_QUALS
        }
        processor.consume(record)
    }

    companion object
    {
        private val logger = LogManager.getLogger(ScanTask::class.java)
    }
}

// Counts one task's records at each stage.
internal data class RecordCounts(
    // Records the task read from file.
    var decoded: Long = 0,
    // Records that were requested by the caller (regions and/or unmapped).
    var requested: Long = 0,
    // Records that passed the filter and went to the consumer function.
    var consumed: Long = 0
)

// Query the fully unmapped record block.
internal class BamUnmappedTask(
    description: String,
    request: ScanRequest,
    private val threadReaders: ThreadReaders
) :
    ScanTask(description, request)
{
    override fun read(processor: RecordProcessor, counts: RecordCounts)
    {
        threadReaders.get().samReader.queryUnmapped().use { records ->
            records.forEach { record ->
                if (shouldConsume(record, processor, counts))
                {
                    consume(record, processor)
                }
            }
        }
    }

    override fun isRequested(record: SAMRecord): Boolean = true
}

// Query all records which start in the given genomic regions.
internal class BamIntervalsTask(
    private val intervals: List<QueryInterval>,
    description: String,
    request: ScanRequest,
    private val threadReaders: ThreadReaders
) :
    ScanTask(description, request)
{
    override fun read(processor: RecordProcessor, counts: RecordCounts)
    {
        threadReaders.get().samReader.queryOverlapping(intervals.toTypedArray()).use { records ->
            records.forEach { record ->
                if (shouldConsume(record, processor, counts))
                {
                    consume(record, processor)
                }
            }
        }
    }

    override fun isRequested(record: SAMRecord): Boolean = isStartInIntervals(record, intervals)
}

// Reads the records in the given CRAM containers that satisfy the request. Handles mapped and unmapped records.
// Only for CRAM. Optimised for faster CRAM decode.
internal class CramContainerSpanTask(
    private val containers: List<CramContainer>,
    description: String,
    request: ScanRequest,
    private val threadReaders: ThreadReaders
) :
    ScanTask(description, request)
{
    private val intervals = containers.flatMap { it.intervals }.distinct().sorted()

    override fun read(processor: RecordProcessor, counts: RecordCounts)
    {
        val cramReader = threadReaders.get().cramReader
        for (cramContainer in containers)
        {
            val container = cramReader.readContainer(cramContainer.offset)
            val recordsWithoutBaseQuals = cramReader.decodeWithoutBaseQuals(container)
            val records = recordsWithoutBaseQuals ?: cramReader.decode(container)
            val consumeIndices = records.indices.filter { i -> shouldConsume(records[i], processor, counts) }
            if (consumeIndices.isEmpty())
            {
                continue
            }

            // only containers with records to consume are decoded again with base quals
            val outputRecords =if (request.includeBaseQuals && recordsWithoutBaseQuals != null) cramReader.decode(container) else records
            for (i in consumeIndices)
            {
                check(outputRecords[i].readName == records[i].readName) { "CRAM container decodes differ at offset ${cramContainer.offset}" }
                consume(outputRecords[i], processor)
            }
        }
    }

    override fun isRequested(record: SAMRecord): Boolean
    {
        return if (record.referenceIndex == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX)
            request.includeUnmapped
        else
            isStartInIntervals(record, intervals)
    }
}

internal data class CramContainer(
    val offset: Long,
    val endOffset: Long,
    val intervals: List<QueryInterval>
)

// The intervals must be sorted and must not overlap.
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
