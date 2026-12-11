package com.hartwig.hmftools.common.bam.reader;

import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;
import java.util.function.Consumer;
import java.util.function.Predicate;

import htsjdk.samtools.CRAMCRAIIndexer;
import htsjdk.samtools.CRAMContainerStreamWriter;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.cram.io.ITF8;
import htsjdk.samtools.cram.ref.ReferenceSource;
import htsjdk.samtools.cram.structure.CRAMEncodingStrategy;
import htsjdk.samtools.cram.structure.CompressionHeaderEncodingMap;
import htsjdk.samtools.cram.structure.DataSeries;
import htsjdk.samtools.cram.structure.EncodingDescriptor;
import htsjdk.samtools.cram.structure.EncodingID;
import htsjdk.samtools.reference.FastaSequenceIndexCreator;
import htsjdk.samtools.seekablestream.SeekableFileStream;

// Builds small coordinate-sorted BAM and CRAM files on a random reference genome with contigs 1 and 2, which share the same bases.
public final class TestBamFiles
{
    public static final int REF_LENGTH = 1000;
    public static final String TELOMERIC_BASES = "TTAGGGTTAGGGTTAGGGTT";

    private static final String REF_BASES = createRefBases();
    public static final SAMFileHeader HEADER = createHeader();

    private TestBamFiles() { }

    public static String refBases(int start)
    {
        return REF_BASES.substring(start - 1, start - 1 + 20);
    }

    public static File writeReference(File directory)
    {
        File fastaFile = new File(directory, "ref.fasta");
        if(!fastaFile.exists())
        {
            try
            {
                Files.writeString(fastaFile.toPath(), ">1\n" + REF_BASES + "\n>2\n" + REF_BASES + "\n");
                FastaSequenceIndexCreator.create(fastaFile.toPath(), true);
            }
            catch(IOException e)
            {
                throw new UncheckedIOException(e);
            }
        }
        return fastaFile;
    }

    public static File writeBam(File directory, List<SAMRecord> records)
    {
        File bamFile = new File(directory, "test.bam");
        try(SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(HEADER, true, bamFile))
        {
            records.forEach(writer::addAlignment);
        }
        return bamFile;
    }

    public static File writeCram(File directory, List<SAMRecord> records, CRAMEncodingStrategy encodingStrategy)
    {
        return writeCram(directory, records, encodingStrategy, "test.cram");
    }

    public static File writeCram(File directory, List<SAMRecord> records, CRAMEncodingStrategy encodingStrategy, String fileName)
    {
        File cramFile = new File(directory, fileName);
        try
        {
            // writes records in the given order, unchecked, so tests can build CRAMs that break their sort order
            try(FileOutputStream cramStream = new FileOutputStream(cramFile))
            {
                CRAMContainerStreamWriter writer = new CRAMContainerStreamWriter(
                        encodingStrategy, new ReferenceSource(writeReference(directory)), HEADER, cramStream, null, cramFile.getName());
                writer.writeHeader();
                records.forEach(writer::writeAlignment);
                writer.finish(true);
            }
            try(SeekableFileStream cramStream = new SeekableFileStream(cramFile);
                    FileOutputStream indexStream = new FileOutputStream(cramFile.getPath() + ".crai"))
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

    public static CRAMEncodingStrategy containersOf(int recordsPerContainer)
    {
        return new CRAMEncodingStrategy()
                .setMinimumSingleReferenceSliceSize(1)
                .setReadsPerSlice(recordsPerContainer)
                .setSlicesPerContainer(1);
    }

    // two records per container, with the base quals in the same external block as the given data series
    public static CRAMEncodingStrategy baseQualsSharingBlock(DataSeries baseQualsShareBlockWith)
    {
        CRAMEncodingStrategy encodingStrategy = containersOf(2);
        CompressionHeaderEncodingMap encodingMap = new CompressionHeaderEncodingMap(encodingStrategy);
        encodingMap.putExternalEncoding(
                DataSeries.QS_QualityScore,
                new EncodingDescriptor(EncodingID.EXTERNAL, ITF8.writeUnsignedITF8(baseQualsShareBlockWith.getExternalBlockContentId())),
                encodingMap.getBestExternalCompressor(new byte[0], encodingStrategy));
        encodingStrategy.setCustomCompressionHeaderEncodingMap(encodingMap);
        return encodingStrategy;
    }

    public static ReaderTaskProcessor processorOf(Predicate<SAMRecord> filterWithoutBaseQuals, Consumer<SAMRecord> consumer)
    {
        return new ReaderTaskProcessor()
        {
            @Override
            public boolean filterWithoutBaseQuals(SAMRecord record) { return filterWithoutBaseQuals.test(record); }

            @Override
            public void consume(SAMRecord record) { consumer.accept(record); }
        };
    }

    public static List<SAMRecord> readWithHtsjdk(File directory, File bamFile)
    {
        try(SamReader reader = SamReaderFactory.makeDefault().referenceSequence(writeReference(directory)).open(bamFile))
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

    public static List<String> toSamStrings(List<SAMRecord> records)
    {
        return records.stream().map(SAMRecord::getSAMString).toList();
    }

    public static List<String> toSortedSamStrings(List<SAMRecord> records)
    {
        return toSamStrings(records).stream().sorted().toList();
    }

    public static SAMRecord mappedRead(
            String name, boolean firstOfPair, String contig, int start, String mateContig, int mateStart, String bases)
    {
        SAMRecord record = pairedRead(name, firstOfPair, bases);
        record.setReferenceName(contig);
        record.setAlignmentStart(start);
        record.setCigarString(bases.length() + "M");
        record.setMappingQuality(60);
        record.setMateReferenceName(mateContig);
        record.setMateAlignmentStart(mateStart);
        int insertSize;
        if(!contig.equals(mateContig))
        {
            insertSize = 0;
        }
        else if(start < mateStart)
        {
            insertSize = mateStart - start + bases.length();
        }
        else
        {
            insertSize = start - mateStart - bases.length();
        }
        record.setInferredInsertSize(insertSize);
        record.setReadNegativeStrandFlag(!firstOfPair);
        record.setMateNegativeStrandFlag(firstOfPair);
        return record;
    }

    public static SAMRecord unmappedRead(String name, boolean firstOfPair, String bases)
    {
        SAMRecord record = pairedRead(name, firstOfPair, bases);
        record.setReadUnmappedFlag(true);
        record.setMateUnmappedFlag(true);
        return record;
    }

    public static String reversed(String bases)
    {
        return new StringBuilder(bases).reverse().toString();
    }

    private static SAMRecord pairedRead(String name, boolean firstOfPair, String bases)
    {
        SAMRecord record = new SAMRecord(HEADER);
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
        SAMFileHeader header = new SAMFileHeader(new SAMSequenceDictionary(List.of(
                new SAMSequenceRecord("1", REF_LENGTH), new SAMSequenceRecord("2", REF_LENGTH))));
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        return header;
    }
}
