package com.hartwig.hmftools.common.bam.reader;

import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.REF_LENGTH;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.mappedRead;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.refBases;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.reversed;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.toSamStrings;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.unmappedRead;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.writeBam;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertThrows;

import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.util.ArrayList;
import java.util.List;
import java.util.function.Consumer;
import java.util.stream.IntStream;
import java.util.stream.Stream;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMFormatException;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMRecordIterator;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;

public class BamRecordReaderTest
{
    @Rule
    public TemporaryFolder mTempFolder = new TemporaryFolder();

    @Test
    public void testReadIntervals()
    {
        // Enough 20 base reads across contig 1 bases 1-900 to fill several BGZF blocks, so some records cross blocks.
        List<SAMRecord> records = IntStream.range(0, 3000).mapToObj(i -> read("1", 1 + i * 900 / 3000, "R" + i)).toList();
        File bamFile = writeBam(mTempFolder.getRoot(), records);

        List<QueryInterval[]> intervalSets = List.of(
                new QueryInterval[] { new QueryInterval(0, 1, REF_LENGTH) },
                // Reads which start before an interval and overlap the interval.
                new QueryInterval[] { new QueryInterval(0, 105, 110), new QueryInterval(0, 500, 500), new QueryInterval(1, 50, 60) },
                // No reads in the region, then no reads on the whole contig, where htsjdk's index gives no chunks.
                new QueryInterval[] { new QueryInterval(0, 950, REF_LENGTH) },
                new QueryInterval[] { new QueryInterval(1, 1, REF_LENGTH) });
        for(QueryInterval[] intervals : intervalSets)
        {
            List<SAMRecord> expected = queryOverlappingWithHtsjdk(bamFile, intervals, ValidationStringency.STRICT);
            List<SAMRecord> actual = readIntervals(bamFile, intervals, ValidationStringency.STRICT);
            assertEquals(toSamStrings(startingIn(expected, intervals)), toSamStrings(actual));
        }
    }

    @Test
    public void testReadIntervalsValidationStringency()
    {
        // An unpaired read flagged first of pair, which STRICT rejects and SILENT reads as htsjdk does.
        SAMRecord invalidRead = read("1", 100, "A");
        invalidRead.setReadPairedFlag(false);
        File bamFile = writeBam(mTempFolder.getRoot(), List.of(invalidRead));
        QueryInterval[] intervals = { new QueryInterval(0, 1, REF_LENGTH) };

        assertThrows(SAMFormatException.class, () -> queryOverlappingWithHtsjdk(bamFile, intervals, ValidationStringency.STRICT));
        assertThrows(SAMFormatException.class, () -> readIntervals(bamFile, intervals, ValidationStringency.STRICT));

        List<SAMRecord> expected = queryOverlappingWithHtsjdk(bamFile, intervals, ValidationStringency.SILENT);
        assertFalse(expected.isEmpty());
        List<SAMRecord> actual = readIntervals(bamFile, intervals, ValidationStringency.SILENT);
        assertEquals(toSamStrings(expected), toSamStrings(actual));
    }

    @Test
    public void testReadUnmapped()
    {
        // Enough unmapped reads to fill several BGZF blocks, after mapped reads on both contigs.
        List<SAMRecord> mappedRecords = IntStream.range(0, 1000)
                .mapToObj(i -> read(i < 500 ? "1" : "2", 1 + i % 500, "M" + i))
                .toList();
        List<SAMRecord> unmappedRecords = IntStream.range(0, 3000)
                .mapToObj(i -> unmappedRead("U" + i, true, reversed(refBases(1 + i % 900))))
                .toList();
        File bamFile = writeBam(mTempFolder.getRoot(), Stream.concat(mappedRecords.stream(), unmappedRecords.stream()).toList());

        List<SAMRecord> expected = queryUnmappedWithHtsjdk(bamFile);
        assertEquals(unmappedRecords.size(), expected.size());
        assertEquals(toSamStrings(expected), toSamStrings(readUnmapped(bamFile)));
    }

    @Test
    public void testReadUnmappedWithoutMappedReads()
    {
        // The index has no mapped reads, so reading starts after the header.
        List<SAMRecord> unmappedRecords = IntStream.range(0, 10)
                .mapToObj(i -> unmappedRead("U" + i, true, reversed(refBases(1 + i))))
                .toList();
        File bamFile = writeBam(mTempFolder.getRoot(), unmappedRecords);

        List<SAMRecord> expected = queryUnmappedWithHtsjdk(bamFile);
        assertEquals(unmappedRecords.size(), expected.size());
        assertEquals(toSamStrings(expected), toSamStrings(readUnmapped(bamFile)));
    }

    @Test
    public void testUnmappedSearchStartDuringRead()
    {
        // Without mapped reads the index gives no search start. Asking for it partway through a read must not move the reader.
        List<SAMRecord> unmappedRecords = IntStream.range(0, 10)
                .mapToObj(i -> unmappedRead("U" + i, true, reversed(refBases(1 + i))))
                .toList();
        File bamFile = writeBam(mTempFolder.getRoot(), unmappedRecords);

        List<SAMRecord> records = new ArrayList<>();
        readWithBamRecordReader(
                bamFile, ValidationStringency.STRICT, reader -> reader.readUnmapped(
                        null, null, record ->
                        {
                            records.add(record);
                            if(records.size() == 5)
                            {
                                reader.unmappedSearchStart();
                            }
                        }));
        assertEquals(toSamStrings(queryUnmappedWithHtsjdk(bamFile)), toSamStrings(records));
    }

    private static SAMRecord read(String contig, int start, String name)
    {
        return mappedRead(name, true, contig, start, contig, start, refBases(start));
    }

    private static List<SAMRecord> startingIn(List<SAMRecord> records, QueryInterval[] intervals)
    {
        return records.stream().filter(record -> ReaderTasks.isStartInIntervals(record, List.of(intervals))).toList();
    }

    private static List<SAMRecord> readIntervals(
            File bamFile, QueryInterval[] intervals, ValidationStringency validationStringency)
    {
        List<SAMRecord> records = new ArrayList<>();
        readWithBamRecordReader(
                bamFile, validationStringency, reader -> reader.readIntervals(List.of(intervals), records::add));
        return records;
    }

    private static List<SAMRecord> readUnmapped(File bamFile)
    {
        List<SAMRecord> records = new ArrayList<>();
        readWithBamRecordReader(bamFile, ValidationStringency.STRICT, reader -> reader.readUnmapped(null, null, records::add));
        return records;
    }

    private static void readWithBamRecordReader(
            File bamFile, ValidationStringency validationStringency, Consumer<BamRecordReader> read)
    {
        try(BamRecordReader reader = new BamRecordReader(bamFile, validationStringency))
        {
            read.accept(reader);
        }
    }

    private static List<SAMRecord> queryOverlappingWithHtsjdk(
            File bamFile, QueryInterval[] intervals, ValidationStringency validationStringency)
    {
        List<SAMRecord> records = new ArrayList<>();
        try(SamReader samReader = openWithHtsjdk(bamFile, validationStringency);
                SAMRecordIterator iterator = samReader.queryOverlapping(intervals))
        {
            iterator.forEachRemaining(records::add);
        }
        catch(IOException e)
        {
            throw new UncheckedIOException(e);
        }
        return records;
    }

    private static List<SAMRecord> queryUnmappedWithHtsjdk(File bamFile)
    {
        List<SAMRecord> records = new ArrayList<>();
        try(SamReader samReader = openWithHtsjdk(bamFile, ValidationStringency.STRICT);
                SAMRecordIterator iterator = samReader.queryUnmapped())
        {
            iterator.forEachRemaining(records::add);
        }
        catch(IOException e)
        {
            throw new UncheckedIOException(e);
        }
        return records;
    }

    private static SamReader openWithHtsjdk(File bamFile, ValidationStringency validationStringency)
    {
        return SamReaderFactory.makeDefault().validationStringency(validationStringency).open(bamFile);
    }
}
