package com.hartwig.hmftools.teal.bam

import htsjdk.samtools.QueryInterval
import htsjdk.samtools.SAMRecord
import htsjdk.samtools.cram.CRAIEntry

// Parameters controlling how nearby query regions are grouped into thread tasks.
// Sequential read is efficient, so it's efficient to continue scanning forward if the next query region is close.
// Up to a point where it would be faster to just seek from scratch in a different task.
private const val BAM_MAX_GAP_BASES = 100_000
private const val BAM_MAX_TASK_BASES = 10_000_000
private const val CRAM_MAX_GAP_BYTES = 1_000_000L
private const val CRAM_MAX_TASK_BYTES = 100_000_000L

internal fun createBamTasks(intervals: List<QueryInterval>, request: ScanRequest, threadReaders: ThreadReaders): List<ScanTask>
{
    val tasks = ArrayList<ScanTask>()
    if (request.includeUnmapped)
    {
        tasks.add(BamUnmappedTask(request, threadReaders))
    }
    groupNearbyIntervals(intervals, BAM_MAX_GAP_BASES, BAM_MAX_TASK_BASES).mapTo(tasks) { group ->
        BamIntervalsTask(group, request, threadReaders)
    }
    return tasks
}

internal fun createCramTasks(
    craiEntries: List<CRAIEntry>, cramFileSize: Long, intervals: List<QueryInterval>, request: ScanRequest,
    threadReaders: ThreadReaders): List<ScanTask>
{
    val containerEntries = craiEntries.groupBy { it.containerStartByteOffset }.toSortedMap()
    val offsets = containerEntries.keys.toList()
    val endOffsets = offsets.drop(1) + cramFileSize
    val selectedContainers = offsets.indices.mapNotNull { i ->
        selectContainer(offsets[i], endOffsets[i], containerEntries.getValue(offsets[i]), intervals, request.includeUnmapped)
    }
    return groupNearbyContainers(selectedContainers, CRAM_MAX_GAP_BYTES, CRAM_MAX_TASK_BYTES).map { span ->
        CramContainerSpanTask(span, request, threadReaders)
    }
}

internal fun groupNearbyIntervals(intervals: List<QueryInterval>, maxGapBases: Int, maxTaskBases: Int): List<List<QueryInterval>>
{
    return groupNearby(splitLongIntervals(intervals, maxTaskBases)) { group, interval ->
        interval.referenceIndex == group.last().referenceIndex &&
                interval.start - group.last().end - 1 <= maxGapBases && interval.end - group.first().start + 1 <= maxTaskBases
    }
}

internal fun groupNearbyContainers(containers: List<CramContainer>, maxGapBytes: Long, maxTaskBytes: Long): List<List<CramContainer>>
{
    return groupNearby(containers) { group, container ->
        container.offset - group.last().endOffset <= maxGapBytes && container.endOffset - group.first().offset <= maxTaskBytes
    }
}

private fun selectContainer(
    offset: Long, endOffset: Long, entries: List<CRAIEntry>, intervals: List<QueryInterval>, includeUnmapped: Boolean): CramContainer?
{
    val overlappingIntervals = entries.flatMap { entry -> findOverlappingIntervals(entry, intervals) }.distinct().sorted()
    val hasSelectedUnmapped = includeUnmapped && entries.any { it.sequenceId == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX }
    return if (overlappingIntervals.isNotEmpty() || hasSelectedUnmapped) CramContainer(offset, endOffset, overlappingIntervals) else null
}

private fun findOverlappingIntervals(entry: CRAIEntry, intervals: List<QueryInterval>): List<QueryInterval>
{
    require(entry.sequenceId >= SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX) { "CRAI entry has no single contig: $entry" }
    if (entry.sequenceId == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX)
    {
        return emptyList()
    }

    val entryEnd = entry.alignmentStart + entry.alignmentSpan - 1
    val firstIndex = -intervals.binarySearch { interval ->
        if (interval.referenceIndex != entry.sequenceId) interval.referenceIndex.compareTo(entry.sequenceId)
        else if (interval.end < entry.alignmentStart) -1 else 1
    } - 1
    return intervals.subList(firstIndex, intervals.size).takeWhile { it.referenceIndex == entry.sequenceId && it.start <= entryEnd }
}

private fun splitLongIntervals(intervals: List<QueryInterval>, maxBases: Int): List<QueryInterval>
{
    return intervals.flatMap { interval ->
        (interval.start..interval.end step maxBases).map { start ->
            QueryInterval(interval.referenceIndex, start, minOf(start + maxBases - 1, interval.end))
        }
    }
}

private fun <T> groupNearby(items: List<T>, isNearby: (List<T>, T) -> Boolean): List<List<T>>
{
    val groups = ArrayList<MutableList<T>>()
    for (item in items)
    {
        val group = groups.lastOrNull()
        if (group != null && isNearby(group, item))
        {
            group.add(item)
        }
        else
        {
            groups.add(mutableListOf(item))
        }
    }
    return groups
}
