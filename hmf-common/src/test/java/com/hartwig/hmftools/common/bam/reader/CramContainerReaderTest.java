package com.hartwig.hmftools.common.bam.reader;

import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.TELOMERIC_BASES;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.baseQualsSharingBlock;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.containersOf;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.mappedRead;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.readWithHtsjdk;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.refBases;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.reversed;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.toSamStrings;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.unmappedRead;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.writeCram;
import static com.hartwig.hmftools.common.bam.reader.TestBamFiles.writeReference;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.UncheckedIOException;
import java.util.ArrayList;
import java.util.List;
import java.util.function.BiFunction;
import java.util.function.IntPredicate;
import java.util.stream.IntStream;

import com.hartwig.hmftools.common.bam.reader.CramContainerReader.DecodedContainer;
import com.hartwig.hmftools.common.bam.reader.CramContainerReader.DeferredBaseQuals;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import htsjdk.samtools.CRAMCRAIIndexer;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.cram.CRAIEntry;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;
import htsjdk.samtools.cram.encoding.readfeatures.BaseQualityScore;
import htsjdk.samtools.cram.encoding.readfeatures.ReadBase;
import htsjdk.samtools.cram.encoding.readfeatures.ReadFeature;
import htsjdk.samtools.cram.ref.CRAMReferenceSource;
import htsjdk.samtools.cram.structure.CRAMCompressionRecord;
import htsjdk.samtools.cram.structure.CompressorCache;
import htsjdk.samtools.cram.structure.Container;
import htsjdk.samtools.cram.structure.DataSeries;

public class CramContainerReaderTest
{
    @Rule
    public TemporaryFolder mTempFolder = new TemporaryFolder();

    // two records per container: A pair, B pair, unmapped U pair
    private final List<SAMRecord> mRecords = List.of(
            mappedRead("A", true, "1", 100, "1", 300, TELOMERIC_BASES),
            mappedRead("A", false, "1", 300, "1", 100, refBases(300)),
            mappedRead("B", true, "1", 500, "1", 700, refBases(500)),
            mappedRead("B", false, "1", 700, "1", 500, refBases(700)),
            unmappedRead("U", true, reversed(refBases(1))),
            unmappedRead("U", false, reversed(refBases(1))));

    // the ref genome region constructor differs between htsjdk versions, so a test on another version overrides this
    protected CRAMReferenceRegion createRefGenomeRegion(CRAMReferenceSource referenceSource, SAMFileHeader header)
    {
        return new CRAMReferenceRegion(referenceSource, header);
    }

    // Each base qual case CRAM stores differently, in containers of two slices of two records:
    // - A: an IUPAC base, which CRAM stores as a read base feature with its own base qual ahead of the base qual array
    // - A mate: a missing base qual, which htsjdk reads as its default
    // - B: no base quals but a mismatch, which CRAM stores as an all missing base qual array
    // - B mate: no base quals and no read features, which CRAM stores without a base qual array
    // - U: unmapped with bases
    // - U mate: unmapped without bases or base quals
    private final List<SAMRecord> mBaseQualCases = List.of(
            withBase(mappedRead("A", true, "1", 100, "1", 300, refBases(100)), 5, 'R'),
            withMissingBaseQual(mappedRead("A", false, "1", 300, "1", 100, refBases(300)), 3),
            withoutBaseQuals(withBase(mappedRead("B", true, "1", 500, "1", 700, refBases(500)), 5, mismatchBase(refBases(500), 5))),
            withoutBaseQuals(mappedRead("B", false, "1", 700, "1", 500, refBases(700))),
            unmappedRead("U", true, reversed(refBases(1))),
            withoutBases(unmappedRead("U", false, reversed(refBases(1)))));

    @Test
    public void testDecodeDeferringBaseQuals()
    {
        File cramFile = writeCram(mTempFolder.getRoot(), mRecords, containersOf(2));
        List<SAMRecord> expected = readWithHtsjdk(mTempFolder.getRoot(), cramFile);
        expected.forEach(record -> record.setBaseQualities(SAMRecord.NULL_QUALS));
        assertEquals(toSamStrings(expected), toSamStrings(decodeDeferringBaseQuals(cramFile)));
    }

    @Test
    public void testDecodeDeferringBaseQualsSharedBlock()
    {
        // base quals share the read name block, so skipping them would corrupt the read names, and the decode keeps them
        File cramFile = writeCram(mTempFolder.getRoot(), mRecords, baseQualsSharingBlock(DataSeries.RN_ReadName));
        assertEquals(toSamStrings(readWithHtsjdk(mTempFolder.getRoot(), cramFile)), toSamStrings(decodeDeferringBaseQuals(cramFile)));
    }

    @Test
    public void testFillBaseQuals()
    {
        File cramFile = writeBaseQualCasesCram();
        List<SAMRecord> filled = flatten(decodeEachContainer(cramFile, (reader, container) -> fillSelected(reader, container, i -> true)));
        assertEquals(toSamStrings(readWithHtsjdk(mTempFolder.getRoot(), cramFile)), toSamStrings(filled));
    }

    @Test
    public void testFillBaseQualsSelected()
    {
        // fills every second record, so each filled record's base quals follow unfilled records' base quals in the block
        File cramFile = writeBaseQualCasesCram();
        List<SAMRecord> expected = readWithHtsjdk(mTempFolder.getRoot(), cramFile);
        for(int i = 0; i < expected.size(); i += 2)
        {
            expected.get(i).setBaseQualities(SAMRecord.NULL_QUALS);
        }
        List<SAMRecord> filled = flatten(
                decodeEachContainer(cramFile, (reader, container) -> fillSelected(reader, container, i -> i % 2 == 1)));
        assertEquals(toSamStrings(expected), toSamStrings(filled));
    }

    @Test
    public void testFillBaseQualsReadFeatureBaseQuals()
    {
        // htsjdk doesn't write base quals as read features without a base qual array, so this swaps one into each decoded slice
        // in place of its last record. Its base qual byte isn't in the block, so only a full decode can give every record's base quals.
        File cramFile = writeBaseQualCasesCram();
        List<SAMRecord> filled = flatten(decodeEachContainer(
                cramFile, (reader, container) ->
                {
                    DeferredBaseQuals decoded = (DeferredBaseQuals) reader.decodeDeferringBaseQuals(container);
                    decoded.sliceCramRecords().forEach(cramRecords -> cramRecords.set(cramRecords.size() - 1, readFeatureBaseQualRecord()));
                    reader.fillBaseQuals(decoded, allIndices(decoded));
                    return decoded.records();
                }));
        assertEquals(toSamStrings(readWithHtsjdk(mTempFolder.getRoot(), cramFile)), toSamStrings(filled));
    }

    @Test
    public void testDecode()
    {
        File cramFile = writeCram(mTempFolder.getRoot(), mRecords, containersOf(2));
        List<SAMRecord> decoded = decodeEachContainer(cramFile, CramContainerReader::decode).stream().flatMap(List::stream).toList();
        assertEquals(toSamStrings(readWithHtsjdk(mTempFolder.getRoot(), cramFile)), toSamStrings(decoded));
    }

    // writes the base qual cases, checking the CRAM has a read base feature and a container of two slices
    private File writeBaseQualCasesCram()
    {
        File cramFile = writeCram(mTempFolder.getRoot(), mBaseQualCases, containersOf(2).setSlicesPerContainer(2));
        List<List<CRAMCompressionRecord>> slices = flatten(decodeEachContainer(
                cramFile, (reader, container) -> container.getSlices().stream()
                        .map(slice -> (List<CRAMCompressionRecord>) slice.deserializeCRAMRecords(
                                new CompressorCache(), ValidationStringency.STRICT))
                        .toList()));
        assertEquals(List.of(2, 2, 2), slices.stream().map(List::size).toList());
        assertTrue(slices.get(0).get(0).getReadFeatures().stream().anyMatch(feature -> feature.getOperator() == ReadBase.operator));
        return cramFile;
    }

    private List<SAMRecord> decodeDeferringBaseQuals(File cramFile)
    {
        return flatten(decodeEachContainer(cramFile, (reader, container) -> reader.decodeDeferringBaseQuals(container).records()));
    }

    // decodes the container deferring base quals, then fills the base quals of the selected records
    private static List<SAMRecord> fillSelected(CramContainerReader reader, Container container, IntPredicate isSelected)
    {
        DecodedContainer decoded = reader.decodeDeferringBaseQuals(container);
        reader.fillBaseQuals(decoded, allIndices(decoded).stream().filter(isSelected::test).toList());
        return decoded.records();
    }

    private static List<Integer> allIndices(DecodedContainer decoded)
    {
        return IntStream.range(0, decoded.records().size()).boxed().toList();
    }

    // a mapped CRAM record with no base qual array and one base qual stored as a read feature
    private static CRAMCompressionRecord readFeatureBaseQualRecord()
    {
        List<ReadFeature> readFeatures = new ArrayList<>(List.of(new BaseQualityScore(1, (byte) 30)));
        return new CRAMCompressionRecord(
                0, 0, 0, "Q", 20, 0, 100, 0, 60, SAMRecord.NULL_QUALS, refBases(100).getBytes(), null, readFeatures, -1, 0, -1, 0, -1);
    }

    private static <T> List<T> flatten(List<List<T>> lists)
    {
        return lists.stream().flatMap(List::stream).toList();
    }

    private static SAMRecord withBase(SAMRecord record, int index, char base)
    {
        byte[] bases = record.getReadBases().clone();
        bases[index] = (byte) base;
        record.setReadBases(bases);
        return record;
    }

    private static char mismatchBase(String bases, int index)
    {
        return bases.charAt(index) == 'A' ? 'C' : 'A';
    }

    private static SAMRecord withMissingBaseQual(SAMRecord record, int index)
    {
        byte[] baseQuals = record.getBaseQualities().clone();
        baseQuals[index] = CRAMCompressionRecord.MISSING_QUALITY_SCORE;
        record.setBaseQualities(baseQuals);
        return record;
    }

    private static SAMRecord withoutBaseQuals(SAMRecord record)
    {
        record.setBaseQualities(SAMRecord.NULL_QUALS);
        return record;
    }

    private static SAMRecord withoutBases(SAMRecord record)
    {
        record.setReadBases(SAMRecord.NULL_SEQUENCE);
        return withoutBaseQuals(record);
    }

    private <T> List<T> decodeEachContainer(File cramFile, BiFunction<CramContainerReader, Container, T> decode)
    {
        List<T> decoded = new ArrayList<>();
        try(CramContainerReader reader = createReader(cramFile))
        {
            containers(cramFile).forEach(container -> decoded.add(decode.apply(reader, reader.readContainer(container))));
        }
        return decoded;
    }

    private static List<CramContainer> containers(File cramFile)
    {
        try(InputStream indexStream = new FileInputStream(cramFile.getPath() + ".crai"))
        {
            List<Long> offsets = CRAMCRAIIndexer.readIndex(indexStream).getCRAIEntries().stream()
                    .map(CRAIEntry::getContainerStartByteOffset)
                    .distinct()
                    .sorted()
                    .toList();
            return IntStream.range(0, offsets.size())
                    .mapToObj(i -> new CramContainer(
                            offsets.get(i), i + 1 < offsets.size() ? offsets.get(i + 1) : cramFile.length(), List.of()))
                    .toList();
        }
        catch(IOException e)
        {
            throw new UncheckedIOException(e);
        }
    }

    private CramContainerReader createReader(File cramFile)
    {
        return new CramContainerReader(
                cramFile, writeReference(mTempFolder.getRoot()), ValidationStringency.STRICT,
                this::createRefGenomeRegion);
    }
}
