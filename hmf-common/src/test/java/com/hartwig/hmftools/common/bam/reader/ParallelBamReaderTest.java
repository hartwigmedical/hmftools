package com.hartwig.hmftools.common.bam.reader;

import static com.hartwig.hmftools.common.bam.reader.ReaderTasks.describeCramSpan;
import static com.hartwig.hmftools.common.bam.reader.ReaderTasks.describeTask;
import static com.hartwig.hmftools.common.bam.reader.ReaderTasks.groupNearbyContainers;
import static com.hartwig.hmftools.common.bam.reader.ReaderTasks.groupNearbyIntervals;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.REF_LENGTH;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.containersOf;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.mappedRead;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.processorOf;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.readWithHtsjdk;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.refBases;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.reversed;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.toSamStrings;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.toSortedSamStrings;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.unmappedRead;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.writeBam;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.writeCram;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.writeReference;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.function.Predicate;
import java.util.stream.IntStream;

import com.hartwig.hmftools.common.region.ChrBaseRegion;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import htsjdk.samtools.BAMRecordCodec;
import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFormatException;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.cram.CRAIEntry;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;
import htsjdk.samtools.cram.ref.CRAMReferenceSource;
import htsjdk.samtools.cram.structure.CRAMEncodingStrategy;

public class ParallelBamReaderTest
{
    @Rule
    public TemporaryFolder mTempFolder = new TemporaryFolder();

    private final List<SAMRecord> mRecords = List.of(
            mappedRead("A", true, "1", 100, "1", 300, refBases(100)),
            mappedRead("B", true, "1", 150, "1", 150, refBases(150)),
            mappedRead("A", false, "1", 300, "1", 100, refBases(300)),
            mappedRead("C", true, "1", 600, "1", 600, refBases(600)),
            mappedRead("D", true, "2", 100, "2", 400, refBases(100)),
            mappedRead("D", false, "2", 400, "2", 100, refBases(400)),
            unmappedRead("U", true, reversed(refBases(1))),
            unmappedRead("U", false, reversed(refBases(1))));

    // The ref genome region constructor differs between htsjdk versions, so a test on another version overrides this method.
    protected CRAMReferenceRegion createRefGenomeRegion(CRAMReferenceSource referenceSource, SAMFileHeader header)
    {
        return new CRAMReferenceRegion(referenceSource, header);
    }

    @Test
    public void testCreateTasksRegions()
    {
        // Duplicated, overlapping, nearby and whole-contig regions select each record that starts in them once.
        // C at 600-619 overlaps the region at 615 but doesn't start in it.
        List<ChrBaseRegion> regions = List.of(
                new ChrBaseRegion("1", 90, 120), new ChrBaseRegion("1", 100, 110), new ChrBaseRegion("1", 110, 160),
                new ChrBaseRegion("1", 299, 300), new ChrBaseRegion("1", 615, 630), new ChrBaseRegion("2", 1, REF_LENGTH));
        for(File bamFile : writeAllFormats())
        {
            List<SAMRecord> expected = readWithHtsjdk(mTempFolder.getRoot(), bamFile).stream()
                    .filter(record -> startsAt(record, "1", 100, 150, 300) || record.getReferenceName().equals("2"))
                    .toList();
            List<SAMRecord> scanned = scan(bamFile, regions, false, true, record -> true);
            assertEquals(bamFile.getName(), toSortedSamStrings(expected), toSortedSamStrings(scanned));
        }
    }

    @Test
    public void testCreateTasksUnmapped()
    {
        for(File bamFile : writeAllFormats())
        {
            List<SAMRecord> expected = readWithHtsjdk(mTempFolder.getRoot(), bamFile).stream()
                    .filter(record -> record.getReadName().equals("U"))
                    .toList();
            List<SAMRecord> scanned = scan(bamFile, List.of(), true, true, record -> true);
            assertEquals(bamFile.getName(), toSortedSamStrings(expected), toSortedSamStrings(scanned));
        }
    }

    @Test
    public void testCreateTasksWithoutBaseQuals()
    {
        List<ChrBaseRegion> regions = List.of(new ChrBaseRegion("1", 1, REF_LENGTH), new ChrBaseRegion("2", 1, REF_LENGTH));
        for(File bamFile : writeAllFormats())
        {
            List<SAMRecord> expected = readWithHtsjdk(mTempFolder.getRoot(), bamFile).stream()
                    .filter(record -> !record.getReadName().equals("B"))
                    .toList();
            expected.forEach(record -> record.setBaseQualities(SAMRecord.NULL_QUALS));
            List<SAMRecord> scanned = scan(bamFile, regions, true, false, record -> !record.getReadName().equals("B"));
            assertEquals(bamFile.getName(), toSortedSamStrings(expected), toSortedSamStrings(scanned));
        }
    }

    @Test
    public void testCreateTasksUnsortedCram()
    {
        // Contig 2's container comes before contig 1's, though the header says coordinate sorted.
        List<SAMRecord> unsorted = List.of(
                mappedRead("D", true, "2", 100, "2", 100, refBases(100)), mappedRead("A", true, "1", 100, "1", 100, refBases(100)));
        File cramFile = writeCram(mTempFolder.getRoot(), unsorted, containersOf(1));
        List<ChrBaseRegion> regions = List.of(new ChrBaseRegion("1", 1, 200), new ChrBaseRegion("2", 1, 200));
        List<SAMRecord> expected = readWithHtsjdk(mTempFolder.getRoot(), cramFile);
        assertEquals(toSortedSamStrings(expected), toSortedSamStrings(scan(cramFile, regions, false, true, record -> true)));
    }

    @Test
    public void testValidationStringency() throws IOException
    {
        // The header's @SQ line has a field without a colon, which STRICT rejects and LENIENT tolerates.
        File samFile = new File(mTempFolder.getRoot(), "bad_header.sam");
        Files.writeString(samFile.toPath(), "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:1\tLN:1000\tBAD\n");
        assertThrows(SAMFormatException.class, () -> createReader(samFile, ValidationStringency.STRICT));
        createReader(samFile, ValidationStringency.LENIENT).close();
    }

    @Test
    public void testCreateTasksBamTaskStrategy()
    {
        // Regions 89 bases apart group only with a maximum gap of at least 89, and a 1000 base contig splits into 100 base tasks.
        File bamFile = writeBam(mTempFolder.getRoot(), mRecords);
        List<ChrBaseRegion> nearbyRegions = List.of(new ChrBaseRegion("1", 100, 110), new ChrBaseRegion("1", 200, 210));
        assertEquals(2, createTaskCount(bamFile, nearbyRegions, new ReaderTaskStrategy(88, REF_LENGTH, 1, 0, 1)));
        assertEquals(1, createTaskCount(bamFile, nearbyRegions, new ReaderTaskStrategy(89, REF_LENGTH, 1, 0, 1)));
        assertEquals(10, createTaskCount(bamFile, List.of(new ChrBaseRegion("1", 1, REF_LENGTH)), new ReaderTaskStrategy(0, 100, 1, 0, 1)));
    }

    @Test
    public void testCreateTasksBamUnmappedSplits()
    {
        // Unmapped reads fill several BGZF blocks. Splits every 100 bytes give tasks that read nothing, and other splits fall
        // inside blocks and inside records.
        File bamFile = writeBam(mTempFolder.getRoot(), withManyUnmappedReads(List.of()));
        List<SAMRecord> expected = readWithHtsjdk(mTempFolder.getRoot(), bamFile).stream()
                .filter(SAMRecord::getReadUnmappedFlag)
                .toList();
        for(long maxUnmappedTaskBytes : List.of(100L, 2_000L, Long.MAX_VALUE))
        {
            assertEquals(toSamStrings(expected), toSamStrings(readBamUnmapped(bamFile, maxUnmappedTaskBytes)));
        }
    }

    @Test
    public void testCreateTasksBamUnmappedFalseRecordStart()
    {
        // A read's tag holds copies of an encoded unmapped record, so a split inside the tag finds a false record start. The task
        // before the split reads past that start, and fails.
        byte[] fakeRecord = encode(unmappedRead("F", true, "ACGT"));
        byte[] tag = new byte[fakeRecord.length * 2_000];
        for(int i = 0; i < tag.length; i += fakeRecord.length)
        {
            System.arraycopy(fakeRecord, 0, tag, i, fakeRecord.length);
        }
        SAMRecord read = unmappedRead("T", true, refBases(1));
        read.setAttribute("XB", tag);
        File bamFile = writeBam(mTempFolder.getRoot(), withManyUnmappedReads(List.of(read)));

        assertEquals(3001, readBamUnmapped(bamFile, Long.MAX_VALUE).size());
        IllegalStateException error = assertThrows(IllegalStateException.class, () -> readBamUnmapped(bamFile, 100));
        assertTrue(error.getMessage().endsWith("is not a record start"));
    }

    @Test
    public void testCreateTasksCramTaskStrategy()
    {
        // Containers of 2 records hold A and B, A and C, then the D pair. The regions select the first and third containers but not
        // the second.
        File cramFile = writeCram(mTempFolder.getRoot(), mRecords, containersOf(2));
        List<ChrBaseRegion> regions = List.of(new ChrBaseRegion("1", 100, 160), new ChrBaseRegion("2", 100, 110));
        assertEquals(2, createTaskCount(cramFile, regions, new ReaderTaskStrategy(0, 1, 1, 0, Long.MAX_VALUE)));
        assertEquals(1, createTaskCount(cramFile, regions, new ReaderTaskStrategy(0, 1, 1, Long.MAX_VALUE, Long.MAX_VALUE)));
        assertEquals(2, createTaskCount(cramFile, regions, new ReaderTaskStrategy(0, 1, 1, Long.MAX_VALUE, 1)));
    }

    @Test
    public void testGroupNearbyIntervals()
    {
        // Gaps of 39 and 139 bases with a maximum gap of 100, then a new contig, then an interval split into 1000 base pieces.
        // The first piece doesn't join the interval before it, as the group would span more than 1000 bases.
        List<QueryInterval> intervals = List.of(
                new QueryInterval(0, 1, 10), new QueryInterval(0, 50, 60), new QueryInterval(0, 200, 210),
                new QueryInterval(1, 1, 10), new QueryInterval(1, 100, 2600));
        List<List<List<Integer>>> expected = List.of(
                List.of(List.of(0, 1, 10), List.of(0, 50, 60)),
                List.of(List.of(0, 200, 210)),
                List.of(List.of(1, 1, 10)),
                List.of(List.of(1, 100, 1099)),
                List.of(List.of(1, 1100, 2099)),
                List.of(List.of(1, 2100, 2600)));
        List<List<List<Integer>>> groups = groupNearbyIntervals(intervals, 100, 1000).stream()
                .map(group -> group.stream().map(interval -> List.of(interval.referenceIndex, interval.start, interval.end)).toList())
                .toList();
        assertEquals(expected, groups);
    }

    @Test
    public void testGroupNearbyContainers()
    {
        // Gaps of 0, 30 and 140 bytes with a maximum gap of 100. The 1090 byte container joins neither neighbour,
        // as either group would span more than 1000 bytes.
        List<SelectedCramContainer> containers = List.of(
                container(0, 10), container(10, 20), container(50, 60), container(200, 210),
                container(210, 1300), container(1300, 1310));
        List<List<SelectedCramContainer>> expected = List.of(
                List.of(container(0, 10), container(10, 20), container(50, 60)),
                List.of(container(200, 210)),
                List.of(container(210, 1300)),
                List.of(container(1300, 1310)));
        assertEquals(expected, groupNearbyContainers(containers, 100, 1000));
    }

    @Test
    public void testDescribeTask()
    {
        // Shows the first and last bases of the intervals, without the gaps between intervals.
        SAMSequenceDictionary dictionary = TestBamFiles.HEADER.getSequenceDictionary();
        List<QueryInterval> contig1Intervals = List.of(new QueryInterval(0, 100, 200), new QueryInterval(0, 1500, 2000));
        assertEquals("1:100-2,000", describeTask(contig1Intervals, false, dictionary));
        assertEquals(
                "1:100-2:50",
                describeTask(List.of(new QueryInterval(0, 100, 200), new QueryInterval(1, 10, 50)), false, dictionary));
        assertEquals("unmapped", describeTask(List.of(), true, dictionary));
        assertEquals("1:100-2,000 and unmapped", describeTask(contig1Intervals, true, dictionary));
    }

    @Test
    public void testDescribeCramSpan()
    {
        // Shows the bases the containers hold, from the first entry's start to the last entry's end.
        SAMSequenceDictionary dictionary = TestBamFiles.HEADER.getSequenceDictionary();
        List<CRAIEntry> entries = List.of(
                craiEntry(0, 100, 101), craiEntry(1, 10, 41), craiEntry(SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX, 0, 0));
        assertEquals("1:100-2:50 and unmapped", describeCramSpan(entries, true, dictionary));
        assertEquals("1:100-2:50", describeCramSpan(entries, false, dictionary));
    }

    private List<File> writeAllFormats()
    {
        File bamFile = writeBam(mTempFolder.getRoot(), mRecords);
        File cramFile = writeCram(mTempFolder.getRoot(), mRecords, containersOf(2));
        // The default encoding puts all records in one container, holding both contigs and the unmapped reads.
        File multiRefCramFile = writeCram(mTempFolder.getRoot(), mRecords, new CRAMEncodingStrategy(), "multi_ref.cram");
        return List.of(bamFile, cramFile, multiRefCramFile);
    }

    private List<SAMRecord> scan(
            File bamFile, List<ChrBaseRegion> regions, boolean includeUnmapped, boolean includeBaseQuals,
            Predicate<SAMRecord> filterWithoutBaseQuals)
    {
        List<SAMRecord> scanned = new ArrayList<>();
        ReaderRequest request = new ReaderRequest(
                regions, includeUnmapped, includeBaseQuals, () -> processorOf(filterWithoutBaseQuals, scanned::add));
        try(ParallelBamReader reader = createReader(bamFile, ValidationStringency.STRICT))
        {
            reader.createTasks(request).forEach(ReaderTask::run);
        }
        return scanned;
    }

    // Mapped reads on both contigs, then 3000 unmapped reads with the extra reads in the middle. Contig 1's reads fill the first
    // BGZF block, so the unmapped records' search start is past it.
    private static List<SAMRecord> withManyUnmappedReads(List<SAMRecord> extraUnmappedReads)
    {
        List<SAMRecord> records = new ArrayList<>();
        for(String contig : List.of("1", "2"))
        {
            for(int i = 0; i < 1000; ++i)
            {
                int start = 1 + i * 900 / 1000;
                records.add(mappedRead("M" + i, true, contig, start, contig, start, refBases(start)));
            }
        }
        IntStream.range(0, 1500).forEach(i -> records.add(unmappedRead("U" + i, true, reversed(refBases(1 + i % 900)))));
        records.addAll(extraUnmappedReads);
        IntStream.range(1500, 3000).forEach(i -> records.add(unmappedRead("U" + i, true, reversed(refBases(1 + i % 900)))));
        return records;
    }

    private static byte[] encode(SAMRecord record)
    {
        ByteArrayOutputStream bytes = new ByteArrayOutputStream();
        BAMRecordCodec codec = new BAMRecordCodec(record.getHeader());
        codec.setOutputStream(bytes);
        codec.encode(record);
        return bytes.toByteArray();
    }

    // Reads the unmapped records with each task run in order.
    private List<SAMRecord> readBamUnmapped(File bamFile, long maxUnmappedTaskBytes)
    {
        ReaderTaskStrategy taskStrategy = new ReaderTaskStrategy(0, 1, maxUnmappedTaskBytes, 0, 1);
        List<SAMRecord> records = new ArrayList<>();
        ReaderRequest request = new ReaderRequest(List.of(), true, true, () -> processorOf(record -> true, records::add));
        try(ParallelBamReader reader = new ParallelBamReader(
                bamFile, writeReference(mTempFolder.getRoot()), ValidationStringency.STRICT, this::createRefGenomeRegion, taskStrategy))
        {
            reader.createTasks(request).forEach(ReaderTask::run);
        }
        return records;
    }

    private int createTaskCount(File bamFile, List<ChrBaseRegion> regions, ReaderTaskStrategy taskStrategy)
    {
        ReaderRequest request = new ReaderRequest(
                regions, false, true, () -> processorOf(
                record -> true, record ->
                {
                }));
        try(ParallelBamReader reader = new ParallelBamReader(
                bamFile, writeReference(mTempFolder.getRoot()), ValidationStringency.STRICT, this::createRefGenomeRegion, taskStrategy))
        {
            return reader.createTasks(request).size();
        }
    }

    private ParallelBamReader createReader(File bamFile, ValidationStringency validationStringency)
    {
        return new ParallelBamReader(
                bamFile, writeReference(mTempFolder.getRoot()), validationStringency, this::createRefGenomeRegion);
    }

    private static SelectedCramContainer container(long offset, long endOffset)
    {
        return new SelectedCramContainer(offset, endOffset, List.of());
    }

    private static CRAIEntry craiEntry(int sequenceId, int alignmentStart, int alignmentSpan)
    {
        return new CRAIEntry(sequenceId, alignmentStart, alignmentSpan, 0, 0, 0);
    }

    private static boolean startsAt(SAMRecord record, String contig, int... starts)
    {
        return record.getReferenceName().equals(contig) && Arrays.stream(starts).anyMatch(start -> start == record.getAlignmentStart());
    }
}
