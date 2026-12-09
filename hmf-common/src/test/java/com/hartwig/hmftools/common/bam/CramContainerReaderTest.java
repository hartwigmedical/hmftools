package com.hartwig.hmftools.common.bam;

import static org.junit.Assert.assertEquals;

import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Random;
import java.util.Set;
import java.util.function.Consumer;
import java.util.function.Predicate;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import htsjdk.samtools.CRAMCRAIIndexer;
import htsjdk.samtools.CRAMFileWriter;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;
import htsjdk.samtools.cram.io.ITF8;
import htsjdk.samtools.cram.ref.CRAMReferenceSource;
import htsjdk.samtools.cram.ref.ReferenceSource;
import htsjdk.samtools.cram.structure.CRAMEncodingStrategy;
import htsjdk.samtools.cram.structure.CompressionHeaderEncodingMap;
import htsjdk.samtools.cram.structure.DataSeries;
import htsjdk.samtools.cram.structure.EncodingDescriptor;
import htsjdk.samtools.cram.structure.EncodingID;
import htsjdk.samtools.reference.FastaSequenceIndexCreator;
import htsjdk.samtools.seekablestream.SeekableFileStream;

public class CramContainerReaderTest
{
    private static final int REF_LENGTH = 1000;
    private static final int RECORDS_PER_CONTAINER = 2;
    private static final String TELOMERIC_BASES = "TTAGGGTTAGGGTTAGGGTT";

    @Rule
    public TemporaryFolder mTempFolder = new TemporaryFolder();

    private final String mRefBases = createRefBases();
    private final SAMFileHeader mHeader = createHeader();

    // two records per container: A pair, B pair, unmapped U pair
    private final List<SAMRecord> mRecords = List.of(
            createMappedRecord("A", true, 100, 300, TELOMERIC_BASES),
            createMappedRecord("A", false, 300, 100, mRefBases.substring(299, 319)),
            createMappedRecord("B", true, 500, 700, mRefBases.substring(499, 519)),
            createMappedRecord("B", false, 700, 500, mRefBases.substring(699, 719)),
            createUnmappedRecord("U", true),
            createUnmappedRecord("U", false));

    // the reference region constructor differs between htsjdk versions, so a test on another version overrides this
    protected CRAMReferenceRegion createReferenceRegion(CRAMReferenceSource referenceSource, SAMFileHeader header)
    {
        return new CRAMReferenceRegion(referenceSource, header);
    }

    @Test
    public void testRead()
    {
        File cramFile = writeCram(pairPerContainer());
        assertEquals(toSamStrings(readWithHtsjdk(cramFile)), toSamStrings(readAllSpans(cramFile, CramContainerReader::read)));
    }

    @Test
    public void testReadWithoutBaseQuals()
    {
        File cramFile = writeCram(pairPerContainer());
        List<SAMRecord> expected = readWithHtsjdk(cramFile);
        expected.forEach(record -> record.setBaseQualities(SAMRecord.NULL_QUALS));
        assertEquals(toSamStrings(expected), toSamStrings(readAllSpans(cramFile, CramContainerReader::readWithoutBaseQuals)));
    }

    @Test
    public void testReadWithoutBaseQualsSharedBlock()
    {
        // base quals share the read name block, so skipping them would corrupt the read names
        File cramFile = writeCram(baseQualsSharingBlock(DataSeries.RN_ReadName));
        List<SAMRecord> expected = readWithHtsjdk(cramFile);
        expected.forEach(record -> record.setBaseQualities(SAMRecord.NULL_QUALS));
        assertEquals(toSamStrings(expected), toSamStrings(readAllSpans(cramFile, CramContainerReader::readWithoutBaseQuals)));
    }

    @Test
    public void testReadFiltered()
    {
        // A's non-telomeric mate in the same container passes, B's and U's containers fail without decoding base quals
        File cramFile = writeCram(pairPerContainer());
        List<String> recordsSeenWithBaseQuals = new ArrayList<>();
        List<SAMRecord> accepted = readTelomericFragments(cramFile, recordsSeenWithBaseQuals);

        assertEquals(toSamStrings(readFragmentWithHtsjdk(cramFile, "A")), toSamStrings(accepted));
        assertEquals(List.of("A", "A"), recordsSeenWithBaseQuals);
    }

    @Test
    public void testReadFilteredSharedBlock()
    {
        // base quals can't be skipped, so every container is decoded with them
        File cramFile = writeCram(baseQualsSharingBlock(DataSeries.RN_ReadName));
        List<String> recordsSeenWithBaseQuals = new ArrayList<>();
        List<SAMRecord> accepted = readTelomericFragments(cramFile, recordsSeenWithBaseQuals);

        assertEquals(toSamStrings(readFragmentWithHtsjdk(cramFile, "A")), toSamStrings(accepted));
        assertEquals(List.of("A", "A", "B", "B", "U", "U"), recordsSeenWithBaseQuals);
    }

    @Test
    public void testSplitMultiRefContainer()
    {
        // default encoding puts all records in one container, holding both contig 1 and unmapped reads
        File cramFile = writeCram(new CRAMEncodingStrategy());
        List<CramContainerSpan> allSpans = CramContainerSpan.split(cramFile, entry -> true, 1);

        assertEquals(1, allSpans.size());
        assertEquals(allSpans, CramContainerSpan.split(cramFile, entry -> entry.getSequenceId() == 0, 1));
        assertEquals(allSpans, CramContainerSpan.split(
                cramFile, entry -> entry.getSequenceId() == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX, 1));
    }

    @Test
    public void testSplit()
    {
        File cramFile = writeCram(pairPerContainer());
        assertEquals(3, CramContainerSpan.split(cramFile, entry -> true, 1).size());
        assertEquals(2, CramContainerSpan.split(cramFile, entry -> true, 2).size());

        List<CramContainerSpan> unmappedSpans = CramContainerSpan.split(
                cramFile, entry -> entry.getSequenceId() == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX, 100);
        List<SAMRecord> unmappedRecords = new ArrayList<>();
        try(CramContainerReader reader = createReader(cramFile))
        {
            unmappedSpans.forEach(span -> reader.read(span, unmappedRecords::add));
        }
        assertEquals(List.of("U", "U"), unmappedRecords.stream().map(SAMRecord::getReadName).toList());
    }

    private interface SpanRead
    {
        void read(CramContainerReader reader, CramContainerSpan span, Consumer<SAMRecord> action);
    }

    // reads as Teal does: a telomeric read adds its name in the action, and a later record with that name then passes the filter
    private List<SAMRecord> readTelomericFragments(File cramFile, List<String> recordsSeenWithBaseQuals)
    {
        Set<String> acceptedNames = new HashSet<>();
        Predicate<SAMRecord> filter = record ->
        {
            if(record.getBaseQualities().length > 0)
            {
                recordsSeenWithBaseQuals.add(record.getReadName());
            }
            return record.getReadString().contains("TTAGGGTTAGGG") || acceptedNames.contains(record.getReadName());
        };
        return readAllSpans(cramFile, (reader, span, action) ->
                reader.readFiltered(span, filter, record -> { acceptedNames.add(record.getReadName()); action.accept(record); }));
    }

    private List<SAMRecord> readFragmentWithHtsjdk(File cramFile, String readName)
    {
        return readWithHtsjdk(cramFile).stream().filter(record -> record.getReadName().equals(readName)).toList();
    }

    private List<SAMRecord> readAllSpans(File cramFile, SpanRead spanRead)
    {
        List<SAMRecord> records = new ArrayList<>();
        try(CramContainerReader reader = createReader(cramFile))
        {
            CramContainerSpan.split(cramFile, entry -> true, 1).forEach(span -> spanRead.read(reader, span, records::add));
        }
        return records;
    }

    private CramContainerReader createReader(File cramFile)
    {
        ReferenceSource referenceSource = new ReferenceSource(writeReference());
        return new CramContainerReader(cramFile, header -> createReferenceRegion(referenceSource, header));
    }

    private List<SAMRecord> readWithHtsjdk(File cramFile)
    {
        try(SamReader reader = SamReaderFactory.makeDefault().referenceSequence(writeReference()).open(cramFile))
        {
            List<SAMRecord> records = new ArrayList<>();
            reader.forEach(records::add);
            return records;
        }
        catch(IOException e)
        {
            throw new UncheckedIOException(e);
        }
    }

    private static List<String> toSamStrings(List<SAMRecord> records)
    {
        return records.stream().map(SAMRecord::getSAMString).toList();
    }

    private static CRAMEncodingStrategy pairPerContainer()
    {
        return new CRAMEncodingStrategy()
                .setMinimumSingleReferenceSliceSize(1)
                .setReadsPerSlice(RECORDS_PER_CONTAINER)
                .setSlicesPerContainer(1);
    }

    private static CRAMEncodingStrategy baseQualsSharingBlock(DataSeries baseQualsShareBlockWith)
    {
        CRAMEncodingStrategy encodingStrategy = pairPerContainer();
        CompressionHeaderEncodingMap encodingMap = new CompressionHeaderEncodingMap(encodingStrategy);
        encodingMap.putExternalEncoding(DataSeries.QS_QualityScore,
                new EncodingDescriptor(EncodingID.EXTERNAL, ITF8.writeUnsignedITF8(baseQualsShareBlockWith.getExternalBlockContentId())),
                encodingMap.getBestExternalCompressor(new byte[0], encodingStrategy));
        encodingStrategy.setCustomCompressionHeaderEncodingMap(encodingMap);
        return encodingStrategy;
    }

    private File writeCram(CRAMEncodingStrategy encodingStrategy)
    {
        File cramFile = new File(mTempFolder.getRoot(), "test.cram");
        try
        {
            try(FileOutputStream cramStream = new FileOutputStream(cramFile))
            {
                CRAMFileWriter writer = new CRAMFileWriter(
                        encodingStrategy, cramStream, null, true, new ReferenceSource(writeReference()), mHeader, cramFile.getName());
                mRecords.forEach(writer::addAlignment);
                writer.close();
            }
            try(SeekableFileStream cramStream = new SeekableFileStream(cramFile);
                    FileOutputStream indexStream = new FileOutputStream(new File(mTempFolder.getRoot(), "test.cram.crai")))
            {
                CRAMCRAIIndexer.writeIndex(cramStream, indexStream);
            }
        }
        catch(IOException e)
        {
            throw new UncheckedIOException(e);
        }
        return cramFile;
    }

    private File writeReference()
    {
        File fastaFile = new File(mTempFolder.getRoot(), "ref.fasta");
        if(!fastaFile.exists())
        {
            try
            {
                Files.writeString(fastaFile.toPath(), ">1\n" + mRefBases + "\n");
                FastaSequenceIndexCreator.create(fastaFile.toPath(), true);
            }
            catch(IOException e)
            {
                throw new UncheckedIOException(e);
            }
        }
        return fastaFile;
    }

    private static String createRefBases()
    {
        Random random = new Random(1);
        StringBuilder bases = new StringBuilder();
        for(int i = 0; i < REF_LENGTH; ++i)
        {
            bases.append("ACGT".charAt(random.nextInt(4)));
        }
        return bases.toString();
    }

    private static SAMFileHeader createHeader()
    {
        SAMFileHeader header = new SAMFileHeader(new SAMSequenceDictionary(List.of(new SAMSequenceRecord("1", REF_LENGTH))));
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        return header;
    }

    private SAMRecord createMappedRecord(String name, boolean firstOfPair, int start, int mateStart, String bases)
    {
        SAMRecord record = createPairedRecord(name, firstOfPair, bases);
        record.setReferenceName("1");
        record.setAlignmentStart(start);
        record.setCigarString(bases.length() + "M");
        record.setMappingQuality(60);
        record.setMateReferenceName("1");
        record.setMateAlignmentStart(mateStart);
        record.setInferredInsertSize(start < mateStart ? mateStart - start + bases.length() : start - mateStart - bases.length());
        record.setMateNegativeStrandFlag(firstOfPair);
        record.setReadNegativeStrandFlag(!firstOfPair);
        return record;
    }

    private SAMRecord createUnmappedRecord(String name, boolean firstOfPair)
    {
        SAMRecord record = createPairedRecord(name, firstOfPair, new StringBuilder(mRefBases.substring(0, 20)).reverse().toString());
        record.setReadUnmappedFlag(true);
        record.setMateUnmappedFlag(true);
        return record;
    }

    private SAMRecord createPairedRecord(String name, boolean firstOfPair, String bases)
    {
        SAMRecord record = new SAMRecord(mHeader);
        record.setReadName(name);
        record.setReadPairedFlag(true);
        record.setFirstOfPairFlag(firstOfPair);
        record.setSecondOfPairFlag(!firstOfPair);
        record.setReadString(bases);
        byte[] baseQuals = new byte[bases.length()];
        for(int i = 0; i < baseQuals.length; ++i)
        {
            baseQuals[i] = (byte) (i % 30 + 10);
        }
        record.setBaseQualities(baseQuals);
        record.setAttribute("XX", "tag");
        return record;
    }
}
