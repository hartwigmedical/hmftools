package com.hartwig.hmftools.teal.bam

import htsjdk.samtools.QueryInterval
import htsjdk.samtools.SAMRecord
import htsjdk.samtools.SAMSequenceDictionary
import htsjdk.samtools.cram.CRAIEntry

// Parameters controlling how nearby query regions are grouped into thread tasks.
// Sequential read is efficient, so it's efficient to continue scanning forward if the next query region is close.
// Up to a point where it would be faster to just seek from scratch in a different task.
private const val BAM_MAX_GAP_BASES = 100_000
private const val BAM_MAX_TASK_BASES = 10_000_000
private const val CRAM_MAX_GAP_BYTES = 1_000_000L
private const val CRAM_MAX_TASK_BYTES = 10_000_000L

internal fun createBamTasks(
    intervals: List<QueryInterval>, dictionary: SAMSequenceDictionary, request: ScanRequest, threadReaders: ThreadReaders): List<ScanTask>
{
    val tasks = ArrayList<ScanTask>()
    if (request.includeUnmapped)
    {
        tasks.add(BamUnmappedTask(describeTask(listOf(), true, dictionary), request, threadReaders))
    }
    groupNearbyIntervals(intervals, BAM_MAX_GAP_BASES, BAM_MAX_TASK_BASES).mapTo(tasks) { group ->
        BamIntervalsTask(group, describeTask(group, false, dictionary), request, threadReaders)
    }
    return tasks
}

internal fun createCramTasks(
    craiEntries: List<CRAIEntry>, cramFileSize: Long, intervals: List<QueryInterval>, dictionary: SAMSequenceDictionary,
    request: ScanRequest, threadReaders: ThreadReaders): List<ScanTask>
{
    val containerEntries = craiEntries.groupBy { it.containerStartByteOffset }.toSortedMap()
    val offsets = containerEntries.keys.toList()
    val endOffsets = offsets.drop(1) + cramFileSize
    val selectedContainers = offsets.indices.mapNotNull { i ->
        selectContainer(offsets[i], endOffsets[i], containerEntries.getValue(offsets[i]), intervals, request.includeUnmapped)
    }
    return groupNearbyContainers(selectedContainers, CRAM_MAX_GAP_BYTES, CRAM_MAX_TASK_BYTES).map { span ->
        val spanEntries = span.flatMap { container -> containerEntries.getValue(container.offset) }
        CramContainerSpanTask(span, describeCramSpan(spanEntries, request.includeUnmapped, dictionary), request, threadReaders)
    }
}

// Describes the bases a CRAM container span holds, from its containers' index entries.
internal fun describeCramSpan(entries: List<CRAIEntry>, includeUnmapped: Boolean, dictionary: SAMSequenceDictionary): String
{
    val mappedExtents = entries
        .filter { it.sequenceId != SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX }
        .map { QueryInterval(it.sequenceId, it.alignmentStart, it.alignmentStart + it.alignmentSpan - 1) }
    val hasUnmapped = includeUnmapped && entries.any { it.sequenceId == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX }
    return describeTask(mappedExtents, hasUnmapped, dictionary)
}

// Describes a task's regions for its log line, from the first base to the last, without the gaps between intervals.
internal fun describeTask(intervals: List<QueryInterval>, hasUnmapped: Boolean, dictionary: SAMSequenceDictionary): String
{
    val parts = ArrayList<String>()
    if (intervals.isNotEmpty())
    {
        val first = intervals.first()
        val last = intervals.last()
        val firstContig = dictionary.getSequence(first.referenceIndex).sequenceName
        val lastContig = dictionary.getSequence(last.referenceIndex).sequenceName
        parts.add(
            if (first.referenceIndex == last.referenceIndex) String.format("%s:%,d-%,d", firstContig, first.start, last.end)
            else String.format("%s:%,d-%s:%,d", firstContig, first.start, lastContig, last.end))
    }
    if (hasUnmapped)
    {
        parts.add("unmapped")
    }
    return parts.joinToString(" and ")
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
