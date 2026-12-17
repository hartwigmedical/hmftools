package com.hartwig.hmftools.common.bam.reader;

import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.REF_LENGTH;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.TELOMERIC_BASES;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.baseQualsSharingBlock;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.containersOf;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.mappedRead;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.readWithHtsjdk;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.refBases;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.reversed;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.toSamStrings;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.unmappedRead;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.writeBam;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.writeCram;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.writeReference;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.function.Predicate;
import java.util.function.Supplier;

import com.hartwig.hmftools.common.region.ChrBaseRegion;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;
import htsjdk.samtools.cram.ref.CRAMReferenceSource;
import htsjdk.samtools.cram.structure.DataSeries;

public class ReaderTaskTest
{
    @Rule
    public TemporaryFolder mTempFolder = new TemporaryFolder();

    // Two records per container, holding the A pair, the B pair and the unmapped U pair.
    private final List<SAMRecord> mFragments = List.of(
            mappedRead("A", true, "1", 100, "1", 300, TELOMERIC_BASES),
            mappedRead("A", false, "1", 300, "1", 100, refBases(300)),
            mappedRead("B", true, "1", 500, "1", 700, refBases(500)),
            mappedRead("B", false, "1", 700, "1", 500, refBases(700)),
            unmappedRead("U", true, reversed(refBases(1))),
            unmappedRead("U", false, reversed(refBases(1))));

    private final List<ChrBaseRegion> mWholeContig1 = List.of(new ChrBaseRegion("1", 1, REF_LENGTH));

    // The ref genome region constructor differs between htsjdk versions, so a test on another version overrides this method.
    protected CRAMReferenceRegion createRefGenomeRegion(CRAMReferenceSource referenceSource, SAMFileHeader header)
    {
        return new CRAMReferenceRegion(referenceSource, header);
    }

    @Test
    public void testReadCram()
    {
        // The filter sees each record once without base quals, and passes A's telomeric read then its mate.
        // Only A's records get base quals, for the consumer.
        File cramFile = writeCram(mTempFolder.getRoot(), mFragments, containersOf(2));
        TaskResult result = single(read(cramFile, mWholeContig1, true, ReaderTaskTest::telomericFragmentFilter));

        assertEquals(List.of("A", "A", "B", "B", "U", "U"), readNames(result.processor().mFiltered));
        assertTrue(result.processor().mFiltered.stream().allMatch(record -> record.getBaseQualities().length == 0));
        assertEquals(toSamStrings(readFragmentWithHtsjdk(cramFile, "A")), toSamStrings(result.processor().mConsumed));
        assertEquals(List.of(6L, 6L, 2L), countsOf(result.counts()));
    }

    @Test
    public void testReadCramSharedBlock()
    {
        // Base quals can't be skipped, so every container is decoded once with base quals.
        File cramFile = writeCram(mTempFolder.getRoot(), mFragments, baseQualsSharingBlock(DataSeries.RN_ReadName));
        TaskResult result = single(read(cramFile, mWholeContig1, true, ReaderTaskTest::telomericFragmentFilter));

        assertEquals(List.of("A", "A", "B", "B", "U", "U"), readNames(result.processor().mFiltered));
        assertEquals(toSamStrings(readFragmentWithHtsjdk(cramFile, "A")), toSamStrings(result.processor().mConsumed));
        assertEquals(List.of(6L, 6L, 2L), countsOf(result.counts()));
    }

    @Test
    public void testReadCramAll()
    {
        // The consumer gets the passed records in the order the filter passed them.
        File cramFile = writeCram(mTempFolder.getRoot(), mFragments, containersOf(2));
        TaskResult result = single(read(cramFile, mWholeContig1, true, () -> record -> true));

        assertEquals(recordKeys(result.processor().mFiltered), recordKeys(result.processor().mConsumed));
        assertEquals(toSamStrings(readWithHtsjdk(mTempFolder.getRoot(), cramFile)), toSamStrings(result.processor().mConsumed));
        assertEquals(List.of(6L, 6L, 6L), countsOf(result.counts()));
    }

    @Test
    public void testReadCramWithoutBaseQualsSharedBlock()
    {
        File cramFile = writeCram(mTempFolder.getRoot(), mFragments, baseQualsSharingBlock(DataSeries.RN_ReadName));
        List<SAMRecord> expected = readWithHtsjdk(mTempFolder.getRoot(), cramFile);
        expected.forEach(record -> record.setBaseQualities(SAMRecord.NULL_QUALS));
        TaskResult result = single(read(cramFile, mWholeContig1, false, () -> record -> true));

        assertEquals(toSamStrings(expected), toSamStrings(result.processor().mConsumed));
    }

    @Test
    public void testReadCounts()
    {
        // The region 1:110-650 holds B, A's mate and C, and the filter rejects B. A at 100-119 overlaps the region but
        // doesn't start in it, so the BAM reader skips it without decoding. The BAM unmapped task reads U's pair.
        // The CRAM reads one span of containers [A, B], [A's mate, C] and [U, U], skipping D's container.
        List<SAMRecord> records = List.of(
                mappedRead("A", true, "1", 100, "1", 300, refBases(100)),
                mappedRead("B", true, "1", 150, "1", 150, refBases(150)),
                mappedRead("A", false, "1", 300, "1", 100, refBases(300)),
                mappedRead("C", true, "1", 600, "1", 600, refBases(600)),
                mappedRead("D", true, "2", 100, "2", 400, refBases(100)),
                mappedRead("D", false, "2", 400, "2", 100, refBases(400)),
                unmappedRead("U", true, reversed(refBases(1))),
                unmappedRead("U", false, reversed(refBases(1))));
        File bamFile = writeBam(mTempFolder.getRoot(), records);
        File cramFile = writeCram(mTempFolder.getRoot(), records, containersOf(2));
        List<ChrBaseRegion> regions = List.of(new ChrBaseRegion("1", 110, 650));
        Supplier<Predicate<SAMRecord>> createFilter = () -> record -> !record.getReadName().equals("B");
        for(boolean includeBaseQuals : List.of(true, false))
        {
            assertEquals(
                    List.of(List.of(2L, 2L, 2L), List.of(3L, 3L, 2L)),
                    read(bamFile, regions, includeBaseQuals, createFilter).stream().map(result -> countsOf(result.counts())).toList());
            assertEquals(
                    List.of(List.of(6L, 5L, 4L)),
                    read(cramFile, regions, includeBaseQuals, createFilter).stream().map(result -> countsOf(result.counts())).toList());
        }
    }

    // Records the records the reader passes to one task's processor.
    private static class RecordingProcessor implements ReaderTaskProcessor
    {
        private final Predicate<SAMRecord> mFilter;
        final List<SAMRecord> mFiltered = new ArrayList<>();
        final List<SAMRecord> mConsumed = new ArrayList<>();

        RecordingProcessor(Predicate<SAMRecord> filter)
        {
            mFilter = filter;
        }

        @Override
        public boolean filterWithoutBaseQuals(SAMRecord record)
        {
            // Copies the record as the filter sees it, since the reader may later fill in base quals on the same object.
            mFiltered.add(record.deepCopy());
            return mFilter.test(record);
        }

        @Override
        public void consume(SAMRecord record)
        {
            mConsumed.add(record);
        }
    }

    private record TaskResult(
            RecordCounts counts,
            RecordingProcessor processor
    )
    {
    }

    // Filters as Teal does. A telomeric read passes, then later records with its name pass.
    private static Predicate<SAMRecord> telomericFragmentFilter()
    {
        Set<String> seedNames = new HashSet<>();
        return record ->
        {
            if(record.getReadString().contains("TTAGGGTTAGGG"))
            {
                seedNames.add(record.getReadName());
                return true;
            }
            return seedNames.contains(record.getReadName());
        };
    }

    // Reads each task with a new processor, with unmapped records included, and returns each task's counts and processor.
    private List<TaskResult> read(
            File bamFile, List<ChrBaseRegion> regions, boolean includeBaseQuals, Supplier<Predicate<SAMRecord>> createFilter)
    {
        Supplier<RecordingProcessor> createProcessor = () -> new RecordingProcessor(createFilter.get());
        ReaderRequest request = new ReaderRequest(regions, true, includeBaseQuals, createProcessor::get);
        // A CRAM gap wide enough for one task to span the skipped container.
        ReaderTaskStrategy taskStrategy = new ReaderTaskStrategy(
                ReaderTaskStrategy.DEFAULT.bamMaxGapBases(), ReaderTaskStrategy.DEFAULT.bamMaxTaskBases(),
                ReaderTaskStrategy.DEFAULT.bamMaxUnmappedTaskBytes(), Long.MAX_VALUE, Long.MAX_VALUE);
        try(ParallelBamReader reader = new ParallelBamReader(
                bamFile, writeReference(mTempFolder.getRoot()), ValidationStringency.STRICT, this::createRefGenomeRegion, taskStrategy))
        {
            List<TaskResult> results = new ArrayList<>();
            for(ReaderTask task : reader.createTasks(request))
            {
                RecordCounts counts = new RecordCounts();
                RecordingProcessor processor = createProcessor.get();
                task.read(processor, counts);
                results.add(new TaskResult(counts, processor));
            }
            return results;
        }
    }

    private List<SAMRecord> readFragmentWithHtsjdk(File cramFile, String readName)
    {
        return readWithHtsjdk(mTempFolder.getRoot(), cramFile).stream().filter(record -> record.getReadName().equals(readName)).toList();
    }

    private static TaskResult single(List<TaskResult> results)
    {
        assertEquals(1, results.size());
        return results.get(0);
    }

    private static List<Long> countsOf(RecordCounts counts)
    {
        return List.of(counts.mDecoded, counts.mRequested, counts.mConsumed);
    }

    private static List<String> readNames(List<SAMRecord> records)
    {
        return records.stream().map(SAMRecord::getReadName).toList();
    }

    private static List<String> recordKeys(List<SAMRecord> records)
    {
        return records.stream().map(record -> record.getReadName() + " " + record.getFlags()).toList();
    }
}
