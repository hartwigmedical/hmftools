package com.hartwig.hmftools.common.bam.reader;

import static java.lang.Math.min;
import static java.lang.String.format;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.function.BiPredicate;
import java.util.function.LongSupplier;
import java.util.function.ToIntFunction;
import java.util.stream.Collectors;

import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.cram.CRAIEntry;

// Splits a read request into tasks over nearby BAM intervals or CRAM containers.
final class ReaderTasks
{
    static List<ReaderTask> createBamTasks(
            List<QueryInterval> intervals, SAMSequenceDictionary dictionary, ReaderRequest request, ThreadReaders threadReaders,
            ReaderTaskStrategy strategy, LongSupplier unmappedSearchStartFileOffset, long fileSize)
    {
        List<ReaderTask> tasks = new ArrayList<>();
        if(request.includeUnmapped())
        {
            tasks.addAll(createBamUnmappedTasks(
                    unmappedSearchStartFileOffset.getAsLong(), fileSize, strategy.bamMaxUnmappedTaskBytes(), request, threadReaders));
        }
        groupNearbyIntervals(intervals, strategy.bamMaxGapBases(), strategy.bamMaxTaskBases())
                .forEach(group -> tasks.add(new BamIntervalsTask(group, describeTask(group, false, dictionary), request, threadReaders)));
        return tasks;
    }

    // Selects the containers holding requested records from the CRAM index, and groups nearby containers into tasks.
    static List<ReaderTask> createCramTasks(
            List<CRAIEntry> craiEntries, long cramFileSize, List<QueryInterval> intervals, SAMSequenceDictionary dictionary,
            ReaderRequest request, ThreadReaders threadReaders, ReaderTaskStrategy strategy)
    {
        TreeMap<Long, List<CRAIEntry>> containerEntries = craiEntries.stream()
                .collect(Collectors.groupingBy(CRAIEntry::getContainerStartByteOffset, TreeMap::new, Collectors.toList()));
        List<SelectedCramContainer> selectedContainers = new ArrayList<>();
        for(Map.Entry<Long, List<CRAIEntry>> entry : containerEntries.entrySet())
        {
            Long nextOffset = containerEntries.higherKey(entry.getKey());
            long endOffset = nextOffset != null ? nextOffset : cramFileSize;
            SelectedCramContainer container = selectContainer(
                    entry.getKey(), endOffset, entry.getValue(), intervals, request.includeUnmapped());
            if(container != null)
            {
                selectedContainers.add(container);
            }
        }
        return groupNearbyContainers(selectedContainers, strategy.cramMaxGapBytes(), strategy.cramMaxTaskBytes()).stream()
                .map(span ->
                {
                    List<CRAIEntry> spanEntries = span.stream()
                            .flatMap(container -> containerEntries.get(container.offset()).stream())
                            .toList();
                    String description = describeCramSpan(spanEntries, request.includeUnmapped(), dictionary);
                    return (ReaderTask) new CramContainerSpanTask(span, description, request, threadReaders);
                })
                .toList();
    }

    // Describes the bases a CRAM container span holds, from its containers' index entries.
    static String describeCramSpan(List<CRAIEntry> entries, boolean includeUnmapped, SAMSequenceDictionary dictionary)
    {
        List<QueryInterval> mappedExtents = entries.stream()
                .filter(entry -> entry.getSequenceId() != SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX)
                .map(entry -> new QueryInterval(
                        entry.getSequenceId(), entry.getAlignmentStart(), entry.getAlignmentStart() + entry.getAlignmentSpan() - 1))
                .toList();
        boolean hasUnmapped = includeUnmapped
                && entries.stream().anyMatch(entry -> entry.getSequenceId() == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX);
        return describeTask(mappedExtents, hasUnmapped, dictionary);
    }

    // Describes a task's regions for its log line, from the first base to the last, without the gaps between intervals.
    static String describeTask(List<QueryInterval> intervals, boolean hasUnmapped, SAMSequenceDictionary dictionary)
    {
        List<String> parts = new ArrayList<>();
        if(!intervals.isEmpty())
        {
            QueryInterval first = intervals.get(0);
            QueryInterval last = intervals.get(intervals.size() - 1);
            String firstContig = dictionary.getSequence(first.referenceIndex).getSequenceName();
            String lastContig = dictionary.getSequence(last.referenceIndex).getSequenceName();
            if(first.referenceIndex == last.referenceIndex)
            {
                parts.add(format("%s:%,d-%,d", firstContig, first.start, last.end));
            }
            else
            {
                parts.add(format("%s:%,d-%s:%,d", firstContig, first.start, lastContig, last.end));
            }
        }
        if(hasUnmapped)
        {
            parts.add("unmapped");
        }
        return String.join(" and ", parts);
    }

    // Groups nearby intervals on one contig into tasks of at most the max bases, splitting longer intervals first.
    static List<List<QueryInterval>> groupNearbyIntervals(List<QueryInterval> intervals, int maxGapBases, int maxTaskBases)
    {
        return groupNearby(
                splitLongIntervals(intervals, maxTaskBases), (group, interval) ->
                {
                    QueryInterval first = group.get(0);
                    QueryInterval last = group.get(group.size() - 1);
                    return interval.referenceIndex == last.referenceIndex
                            && interval.start - last.end - 1 <= maxGapBases
                            && interval.end - first.start + 1 <= maxTaskBases;
                });
    }

    // Groups containers that are close in the file into tasks of at most the max bytes.
    static List<List<SelectedCramContainer>> groupNearbyContainers(
            List<SelectedCramContainer> containers, long maxGapBytes, long maxTaskBytes)
    {
        return groupNearby(
                containers, (group, container) ->
                        container.offset() - group.get(group.size() - 1).endOffset() <= maxGapBytes
                                && container.endOffset() - group.get(0).offset() <= maxTaskBytes);
    }

    // The intervals must be sorted and must not overlap.
    static boolean isStartInIntervals(SAMRecord record, List<QueryInterval> intervals)
    {
        return isStartInIntervals(record.getReferenceIndex(), record.getAlignmentStart(), intervals);
    }

    static boolean isStartInIntervals(int referenceIndex, int start, List<QueryInterval> intervals)
    {
        int index = binarySearch(
                intervals, interval ->
                {
                    if(interval.referenceIndex != referenceIndex)
                    {
                        return Integer.compare(interval.referenceIndex, referenceIndex);
                    }
                    else if(interval.end < start)
                    {
                        return -1;
                    }
                    else if(interval.start > start)
                    {
                        return 1;
                    }
                    else
                    {
                        return 0;
                    }
                });
        return index >= 0;
    }

    // Splits the unmapped records into tasks of about the max bytes of the file each. Each task finds its own record start.
    private static List<BamUnmappedTask> createBamUnmappedTasks(
            long searchStartFileOffset, long fileSize, long maxTaskBytes, ReaderRequest request, ThreadReaders threadReaders)
    {
        List<Long> splitFileOffsets = new ArrayList<>();
        splitFileOffsets.add(null);
        for(long offset = searchStartFileOffset; fileSize - offset > maxTaskBytes; offset += maxTaskBytes)
        {
            splitFileOffsets.add(offset + maxTaskBytes);
        }
        splitFileOffsets.add(null);

        int taskCount = splitFileOffsets.size() - 1;
        List<BamUnmappedTask> tasks = new ArrayList<>();
        for(int i = 0; i < taskCount; ++i)
        {
            String description = taskCount == 1 ? "unmapped" : format("unmapped part %d of %d", i + 1, taskCount);
            tasks.add(new BamUnmappedTask(description, request, threadReaders, splitFileOffsets.get(i), splitFileOffsets.get(i + 1)));
        }
        return tasks;
    }

    // Returns the container with the requested intervals it overlaps, or null if it holds no requested records.
    private static SelectedCramContainer selectContainer(
            long offset, long endOffset, List<CRAIEntry> entries, List<QueryInterval> intervals, boolean includeUnmapped)
    {
        List<QueryInterval> overlappingIntervals = entries.stream()
                .flatMap(entry -> findOverlappingIntervals(entry, intervals).stream())
                .distinct()
                .sorted()
                .toList();
        boolean hasSelectedUnmapped = includeUnmapped
                && entries.stream().anyMatch(entry -> entry.getSequenceId() == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX);
        return !overlappingIntervals.isEmpty() || hasSelectedUnmapped
                ? new SelectedCramContainer(offset, endOffset, overlappingIntervals)
                : null;
    }

    private static List<QueryInterval> findOverlappingIntervals(CRAIEntry entry, List<QueryInterval> intervals)
    {
        if(entry.getSequenceId() < SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX)
        {
            throw new IllegalArgumentException("CRAI entry has no single contig: " + entry);
        }
        if(entry.getSequenceId() == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX)
        {
            return List.of();
        }

        int entryEnd = entry.getAlignmentStart() + entry.getAlignmentSpan() - 1;
        int firstIndex = -binarySearch(
                intervals, interval ->
                {
                    if(interval.referenceIndex != entry.getSequenceId())
                    {
                        return Integer.compare(interval.referenceIndex, entry.getSequenceId());
                    }
                    else
                    {
                        return interval.end < entry.getAlignmentStart() ? -1 : 1;
                    }
                }) - 1;
        List<QueryInterval> overlapping = new ArrayList<>();
        for(QueryInterval interval : intervals.subList(firstIndex, intervals.size()))
        {
            if(interval.referenceIndex != entry.getSequenceId() || interval.start > entryEnd)
            {
                break;
            }
            overlapping.add(interval);
        }
        return overlapping;
    }

    private static List<QueryInterval> splitLongIntervals(List<QueryInterval> intervals, int maxBases)
    {
        List<QueryInterval> split = new ArrayList<>();
        for(QueryInterval interval : intervals)
        {
            for(long start = interval.start; start <= interval.end; start += maxBases)
            {
                split.add(new QueryInterval(interval.referenceIndex, (int) start, (int) min(start + maxBases - 1, interval.end)));
            }
        }
        return split;
    }

    private static <T> List<List<T>> groupNearby(List<T> items, BiPredicate<List<T>, T> isNearby)
    {
        List<List<T>> groups = new ArrayList<>();
        for(T item : items)
        {
            List<T> group = groups.isEmpty() ? null : groups.get(groups.size() - 1);
            if(group != null && isNearby.test(group, item))
            {
                group.add(item);
            }
            else
            {
                groups.add(new ArrayList<>(List.of(item)));
            }
        }
        return groups;
    }

    private static <T> int binarySearch(List<T> items, ToIntFunction<T> comparison)
    {
        int low = 0;
        int high = items.size() - 1;
        while(low <= high)
        {
            int mid = (low + high) >>> 1;
            int compared = comparison.applyAsInt(items.get(mid));
            if(compared < 0)
            {
                low = mid + 1;
            }
            else if(compared > 0)
            {
                high = mid - 1;
            }
            else
            {
                return mid;
            }
        }
        return -(low + 1);
    }
}
