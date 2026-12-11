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

import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.UncheckedIOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.function.BiFunction;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import htsjdk.samtools.CRAMCRAIIndexer;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.cram.CRAIEntry;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;
import htsjdk.samtools.cram.ref.CRAMReferenceSource;
import htsjdk.samtools.cram.ref.ReferenceSource;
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

    @Test
    public void testDecodeWithoutBaseQuals()
    {
        File cramFile = writeCram(mTempFolder.getRoot(), mRecords, containersOf(2));
        List<SAMRecord> expected = readWithHtsjdk(mTempFolder.getRoot(), cramFile);
        expected.forEach(record -> record.setBaseQualities(SAMRecord.NULL_QUALS));
        List<SAMRecord> decoded = decodeEachContainer(cramFile, CramContainerReader::decodeWithoutBaseQuals).stream()
                .flatMap(List::stream)
                .toList();
        assertEquals(toSamStrings(expected), toSamStrings(decoded));
    }

    @Test
    public void testDecodeWithoutBaseQualsSharedBlock()
    {
        // base quals share the read name block, so skipping them would corrupt the read names
        File cramFile = writeCram(mTempFolder.getRoot(), mRecords, baseQualsSharingBlock(DataSeries.RN_ReadName));
        assertEquals(Arrays.asList(null, null, null), decodeEachContainer(cramFile, CramContainerReader::decodeWithoutBaseQuals));
    }

    @Test
    public void testDecode()
    {
        File cramFile = writeCram(mTempFolder.getRoot(), mRecords, containersOf(2));
        List<SAMRecord> decoded = decodeEachContainer(cramFile, CramContainerReader::decode).stream().flatMap(List::stream).toList();
        assertEquals(toSamStrings(readWithHtsjdk(mTempFolder.getRoot(), cramFile)), toSamStrings(decoded));
    }

    private List<List<SAMRecord>> decodeEachContainer(File cramFile, BiFunction<CramContainerReader, Container, List<SAMRecord>> decode)
    {
        List<List<SAMRecord>> decoded = new ArrayList<>();
        try(CramContainerReader reader = createReader(cramFile))
        {
            containerOffsets(cramFile).forEach(offset -> decoded.add(decode.apply(reader, reader.readContainer(offset))));
        }
        return decoded;
    }

    private static List<Long> containerOffsets(File cramFile)
    {
        try(InputStream indexStream = new FileInputStream(cramFile.getPath() + ".crai"))
        {
            return CRAMCRAIIndexer.readIndex(indexStream).getCRAIEntries().stream()
                    .map(CRAIEntry::getContainerStartByteOffset)
                    .distinct()
                    .sorted()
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
                cramFile, new ReferenceSource(writeReference(mTempFolder.getRoot())), ValidationStringency.STRICT,
                this::createRefGenomeRegion);
    }
}
