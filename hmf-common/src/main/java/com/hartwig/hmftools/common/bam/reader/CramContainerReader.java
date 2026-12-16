package com.hartwig.hmftools.common.bam.reader;

import static java.lang.String.format;

import java.io.ByteArrayInputStream;
import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.ByteBuffer;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Objects;
import java.util.function.BiFunction;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;
import htsjdk.samtools.cram.build.CramIO;
import htsjdk.samtools.cram.common.CRAMVersion;
import htsjdk.samtools.cram.compression.ExternalCompressor;
import htsjdk.samtools.cram.encoding.readfeatures.BaseQualityScore;
import htsjdk.samtools.cram.encoding.readfeatures.ReadBase;
import htsjdk.samtools.cram.encoding.readfeatures.ReadFeature;
import htsjdk.samtools.cram.encoding.readfeatures.Scores;
import htsjdk.samtools.cram.io.ITF8;
import htsjdk.samtools.cram.ref.CRAMReferenceSource;
import htsjdk.samtools.cram.ref.ReferenceSource;
import htsjdk.samtools.cram.structure.CRAMCompressionRecord;
import htsjdk.samtools.cram.structure.CompressionHeader;
import htsjdk.samtools.cram.structure.CompressorCache;
import htsjdk.samtools.cram.structure.Container;
import htsjdk.samtools.cram.structure.DataSeries;
import htsjdk.samtools.cram.structure.EncodingDescriptor;
import htsjdk.samtools.cram.structure.EncodingID;
import htsjdk.samtools.cram.structure.Slice;
import htsjdk.samtools.cram.structure.block.Block;
import htsjdk.samtools.cram.structure.block.BlockCompressionMethod;
import htsjdk.samtools.seekablestream.SeekableFileStream;

// Reads and decodes single CRAM containers by file offset. Uses htsjdk's decoder with a faster rANS decoder, and can
// skip the base quals until the caller knows which records need them.
final class CramContainerReader implements AutoCloseable
{
    private static final byte DEFAULT_BASE_QUAL = '?' - '!';

    private final SeekableFileStream mStream;
    private final CRAMVersion mVersion;
    private final SAMFileHeader mHeader;
    @Nullable
    private final CramRefGenomeSource mRefGenomeSource;
    private final CRAMReferenceRegion mReferenceRegion;
    private final ValidationStringency mValidationStringency;
    private final CompressorCache mCompressorCache = new RansDecodingCompressorCache();

    CramContainerReader(
            File cramFile, @Nullable File refGenomeFile, ValidationStringency validationStringency,
            BiFunction<CRAMReferenceSource, SAMFileHeader, CRAMReferenceRegion> refGenomeRegionFactory)
    {
        try
        {
            mStream = new SeekableFileStream(cramFile);
        }
        catch(IOException e)
        {
            throw new UncheckedIOException("failed to open CRAM: " + cramFile, e);
        }
        mVersion = CramIO.readCramHeader(mStream).getCRAMVersion();
        mHeader = Container.readSAMFileHeaderContainer(mVersion, mStream, cramFile.getPath());
        mRefGenomeSource = refGenomeFile != null ? new CramRefGenomeSource(refGenomeFile) : null;
        mReferenceRegion = refGenomeRegionFactory.apply(
                mRefGenomeSource != null ? mRefGenomeSource : ReferenceSource.getDefaultCRAMReferenceSource(), mHeader);
        mValidationStringency = validationStringency;
    }

    // Reads the whole container in one file read. htsjdk would read its header from the file one byte at a time.
    Container readContainer(CramContainer cramContainer)
    {
        byte[] containerBytes = new byte[Math.toIntExact(cramContainer.endOffset() - cramContainer.offset())];
        try
        {
            mStream.seek(cramContainer.offset());
            mStream.readFully(containerBytes);
        }
        catch(IOException e)
        {
            throw new UncheckedIOException("failed to read CRAM container at offset " + cramContainer.offset(), e);
        }
        return new Container(mVersion, new ByteArrayInputStream(containerBytes), cramContainer.offset());
    }

    sealed interface DecodedContainer permits FullyDecoded, DeferredBaseQuals
    {
        List<SAMRecord> records();
    }

    record FullyDecoded(List<SAMRecord> records) implements DecodedContainer
    {
    }

    record DeferredBaseQuals(
            Container container,
            int baseQualContentId,
            List<SAMRecord> records,
            List<List<CRAMCompressionRecord>> sliceCramRecords
    ) implements DecodedContainer
    {
    }

    private record SliceBaseQuals(
            byte[] blockContent,
            int[] arrayOffsets,
            int[] arrayLengths
    )
    {
    }

    // Decodes the container faster by leaving the base quals empty, unless skipping them is unsafe.
    // fillBaseQuals() later adds the base quals to the chosen records.
    DecodedContainer decodeDeferringBaseQuals(Container container)
    {
        // If the base quals aren't in their own block, then can't safely decode without them.
        Integer baseQualContentId = getBaseQualContentId(container);
        if(baseQualContentId == null)
        {
            return new FullyDecoded(decode(container));
        }

        List<Slice> slices = container.getSlices();
        List<Block> baseQualBlocks = slices.stream()
                .map(slice -> slice.getSliceBlocks().getExternalBlock(baseQualContentId))
                .filter(Objects::nonNull)
                .toList();
        CompressorCache skipBaseQualCache = new SkipBaseQualCompressorCache(mCompressorCache, baseQualBlocks);

        List<SAMRecord> records = new ArrayList<>(container.getContainerHeader().getNumberOfRecords());
        List<List<CRAMCompressionRecord>> sliceCramRecords = new ArrayList<>(slices.size());
        for(Slice slice : slices)
        {
            List<CRAMCompressionRecord> cramRecords = slice.deserializeCRAMRecords(skipBaseQualCache, mValidationStringency);
            slice.normalizeCRAMRecords(cramRecords, mReferenceRegion);
            for(CRAMCompressionRecord cramRecord : cramRecords)
            {
                SAMRecord record = cramRecord.toSAMRecord(mHeader);
                record.setValidationStringency(mValidationStringency);
                record.setBaseQualities(SAMRecord.NULL_QUALS);
                records.add(record);
            }
            sliceCramRecords.add(cramRecords);
        }
        return new DeferredBaseQuals(container, baseQualContentId, records, sliceCramRecords);
    }

    // Fills the base quals of the records at the given indices. Reads them straight from each slice's base qual block,
    // or decodes the whole container again if a slice stores them in a way this can't follow.
    void fillBaseQuals(DecodedContainer decoded, List<Integer> recordIndices)
    {
        if(decoded instanceof DeferredBaseQuals deferred)
        {
            fillDeferredBaseQuals(deferred, recordIndices);
        }
    }

    List<SAMRecord> decode(Container container)
    {
        return container.getSAMRecords(mValidationStringency, mReferenceRegion, mCompressorCache, mHeader);
    }

    @Override
    public void close()
    {
        try
        {
            mStream.close();
        }
        catch(IOException e)
        {
            throw new UncheckedIOException(e);
        }
        if(mRefGenomeSource != null)
        {
            mRefGenomeSource.close();
        }
    }

    private void fillDeferredBaseQuals(DeferredBaseQuals decoded, List<Integer> recordIndices)
    {
        int sliceCount = decoded.sliceCramRecords().size();
        int[] sliceStarts = new int[sliceCount];
        for(int sliceIndex = 1; sliceIndex < sliceCount; ++sliceIndex)
        {
            sliceStarts[sliceIndex] = sliceStarts[sliceIndex - 1] + decoded.sliceCramRecords().get(sliceIndex - 1).size();
        }

        SliceBaseQuals[] sliceBaseQuals = new SliceBaseQuals[sliceCount];
        for(int recordIndex : recordIndices)
        {
            int sliceIndex = findSliceIndex(sliceStarts, recordIndex);
            if(sliceBaseQuals[sliceIndex] == null)
            {
                sliceBaseQuals[sliceIndex] = readSliceBaseQuals(decoded, sliceIndex);
                if(sliceBaseQuals[sliceIndex] == null)
                {
                    fillBaseQualsFromFullDecode(decoded, recordIndices);
                    return;
                }
            }
        }

        for(int recordIndex : recordIndices)
        {
            int sliceIndex = findSliceIndex(sliceStarts, recordIndex);
            byte[] baseQuals = resolveStoredBaseQuals(sliceBaseQuals[sliceIndex], recordIndex - sliceStarts[sliceIndex]);
            decoded.records().get(recordIndex).setBaseQualities(baseQuals);
        }
    }

    private void fillBaseQualsFromFullDecode(DeferredBaseQuals decoded, List<Integer> recordIndices)
    {
        List<SAMRecord> fullRecords = decode(decoded.container());
        if(fullRecords.size() != decoded.records().size())
        {
            throw new IllegalStateException(format(
                    "CRAM container at offset %d decodes %d records, then %d",
                    decoded.container().getContainerByteOffset(), decoded.records().size(), fullRecords.size()));
        }
        for(int recordIndex : recordIndices)
        {
            SAMRecord record = decoded.records().get(recordIndex);
            SAMRecord fullRecord = fullRecords.get(recordIndex);
            if(!record.getReadName().equals(fullRecord.getReadName()))
            {
                throw new IllegalStateException("CRAM container decodes differ at offset " + decoded.container().getContainerByteOffset());
            }
            record.setBaseQualities(fullRecord.getBaseQualities());
        }
    }

    // Finds where each record's base quals start in the slice's base qual block. Returns null if a record keeps base
    // quals in read features without a base qual array, since only htsjdk's full decode handles that.
    @Nullable
    private SliceBaseQuals readSliceBaseQuals(DeferredBaseQuals decoded, int sliceIndex)
    {
        List<CRAMCompressionRecord> cramRecords = decoded.sliceCramRecords().get(sliceIndex);
        int[] arrayOffsets = new int[cramRecords.size()];
        int[] arrayLengths = new int[cramRecords.size()];
        int offset = 0;
        for(int i = 0; i < cramRecords.size(); ++i)
        {
            CRAMCompressionRecord cramRecord = cramRecords.get(i);
            int readFeatureBaseQualCount = countReadFeatureBaseQuals(cramRecord);
            offset += readFeatureBaseQualCount;
            arrayOffsets[i] = offset;
            if(hasBaseQualArray(cramRecord))
            {
                arrayLengths[i] = cramRecord.getReadLength();
                offset += cramRecord.getReadLength();
            }
            else if(readFeatureBaseQualCount > 0 || hasReadFeatureScores(cramRecord))
            {
                return null;
            }
        }

        Container container = decoded.container();
        Block block = container.getSlices().get(sliceIndex).getSliceBlocks().getExternalBlock(decoded.baseQualContentId());
        int blockSize = block != null ? block.getUncompressedContentSize() : 0;
        if(blockSize != offset)
        {
            throw new IllegalStateException(format(
                    "CRAM container at offset %d slice %d records use %d base qual bytes, but the block has %d",
                    container.getContainerByteOffset(), sliceIndex, offset, blockSize));
        }

        byte[] blockContent = block != null ? block.getUncompressedContent(mCompressorCache) : new byte[0];
        if(blockContent.length != blockSize)
        {
            throw new IllegalStateException(format(
                    "CRAM container at offset %d slice %d has base qual block of %d bytes, expected %d",
                    container.getContainerByteOffset(), sliceIndex, blockContent.length, blockSize));
        }
        return new SliceBaseQuals(blockContent, arrayOffsets, arrayLengths);
    }

    private static int findSliceIndex(int[] sliceStarts, int recordIndex)
    {
        int sliceIndex = sliceStarts.length - 1;
        while(sliceStarts[sliceIndex] > recordIndex)
        {
            --sliceIndex;
        }
        return sliceIndex;
    }

    // Copies one record's base quals from the block, converting missing values as htsjdk does.
    private static byte[] resolveStoredBaseQuals(SliceBaseQuals sliceBaseQuals, int sliceRecordIndex)
    {
        int offset = sliceBaseQuals.arrayOffsets()[sliceRecordIndex];
        byte[] baseQuals = Arrays.copyOfRange(
                sliceBaseQuals.blockContent(), offset, offset + sliceBaseQuals.arrayLengths()[sliceRecordIndex]);
        int missingCount = 0;
        for(int i = 0; i < baseQuals.length; ++i)
        {
            if(baseQuals[i] == CRAMCompressionRecord.MISSING_QUALITY_SCORE)
            {
                baseQuals[i] = DEFAULT_BASE_QUAL;
                ++missingCount;
            }
        }
        return missingCount == baseQuals.length ? SAMRecord.NULL_QUALS : baseQuals;
    }

    // Uses the same rule as htsjdk's decoder for whether a record stores a base qual array.
    private static boolean hasBaseQualArray(CRAMCompressionRecord cramRecord)
    {
        if(cramRecord.isSegmentUnmapped())
        {
            return !cramRecord.isUnknownBases() && cramRecord.isForcePreserveQualityScores();
        }
        return cramRecord.isForcePreserveQualityScores();
    }

    // Counts the base quals the record's read features store in the block ahead of its base qual array.
    private static int countReadFeatureBaseQuals(CRAMCompressionRecord cramRecord)
    {
        List<ReadFeature> readFeatures = cramRecord.getReadFeatures();
        if(cramRecord.isSegmentUnmapped() || readFeatures == null)
        {
            return 0;
        }
        int count = 0;
        for(ReadFeature readFeature : readFeatures)
        {
            if(readFeature.getOperator() == ReadBase.operator || readFeature.getOperator() == BaseQualityScore.operator)
            {
                ++count;
            }
        }
        return count;
    }

    private static boolean hasReadFeatureScores(CRAMCompressionRecord cramRecord)
    {
        List<ReadFeature> readFeatures = cramRecord.getReadFeatures();
        if(cramRecord.isSegmentUnmapped() || readFeatures == null)
        {
            return false;
        }
        for(ReadFeature readFeature : readFeatures)
        {
            if(readFeature.getOperator() == Scores.operator)
            {
                return true;
            }
        }
        return false;
    }

    // Finds the external block holding the base quals. Returns null if another data series or the embedded reference
    // may share the block, since skipping a shared block would corrupt other fields.
    @Nullable
    private static Integer getBaseQualContentId(Container container)
    {
        CompressionHeader compressionHeader = container.getCompressionHeader();
        EncodingDescriptor baseQualDescriptor =
                compressionHeader.getEncodingMap().getEncodingDescriptorForDataSeries(DataSeries.QS_QualityScore);
        if(baseQualDescriptor == null || baseQualDescriptor.getEncodingID() != EncodingID.EXTERNAL)
        {
            return null;
        }

        int contentId = ITF8.readUnsignedITF8(baseQualDescriptor.getEncodingParameters());
        List<EncodingDescriptor> otherDescriptors = new ArrayList<>(compressionHeader.getTagEncodingMap().values());
        for(DataSeries dataSeries : DataSeries.values())
        {
            EncodingDescriptor descriptor = compressionHeader.getEncodingMap().getEncodingDescriptorForDataSeries(dataSeries);
            if(dataSeries != DataSeries.QS_QualityScore && descriptor != null)
            {
                otherDescriptors.add(descriptor);
            }
        }

        boolean isShared = otherDescriptors.stream().anyMatch(descriptor ->
        {
            List<Integer> contentIds = getExternalContentIds(
                    descriptor.getEncodingID(), ByteBuffer.wrap(descriptor.getEncodingParameters()));
            return contentIds == null || contentIds.contains(contentId);
        });
        if(isShared || container.getSlices().stream().anyMatch(slice -> slice.getEmbeddedReferenceContentID() == contentId))
        {
            return null;
        }
        return contentId;
    }

    // Lists the external blocks an encoding reads from. Returns null for an unknown encoding, which might read any
    // block.
    @Nullable
    private static List<Integer> getExternalContentIds(EncodingID encodingId, ByteBuffer params)
    {
        return switch(encodingId)
        {
            case EXTERNAL -> List.of(ITF8.readUnsignedITF8(params));
            case BYTE_ARRAY_STOP ->
            {
                params.get();
                yield List.of(ITF8.readUnsignedITF8(params));
            }
            case BYTE_ARRAY_LEN ->
            {
                List<Integer> lengthContentIds = readNestedExternalContentIds(params);
                List<Integer> valueContentIds = readNestedExternalContentIds(params);
                if(lengthContentIds == null || valueContentIds == null)
                {
                    yield null;
                }
                List<Integer> contentIds = new ArrayList<>(lengthContentIds);
                contentIds.addAll(valueContentIds);
                yield contentIds;
            }
            case NULL, GOLOMB, HUFFMAN, BETA, SUBEXPONENTIAL, GOLOMB_RICE, GAMMA -> List.of();
            default -> null;
        };
    }

    @Nullable
    private static List<Integer> readNestedExternalContentIds(ByteBuffer params)
    {
        int id = ITF8.readUnsignedITF8(params);
        int size = ITF8.readUnsignedITF8(params);
        ByteBuffer nestedParams = params.slice(params.position(), size);
        params.position(params.position() + size);

        EncodingID encodingId = Arrays.stream(EncodingID.values()).filter(value -> value.getId() == id).findFirst().orElse(null);
        return encodingId != null ? getExternalContentIds(encodingId, nestedParams) : null;
    }

    // Decodes rANS blocks with our own decoder, which is much faster than htsjdk's.
    private static class RansDecodingCompressorCache extends CompressorCache
    {
        private final Rans4x8Decoder mRansDecoder = new Rans4x8Decoder();
        private final ExternalCompressor mRansCompressor = new ExternalCompressor(BlockCompressionMethod.RANS)
        {
            @Override
            public byte[] uncompress(byte[] data)
            {
                return mRansDecoder.decode(data);
            }

            @Override
            public byte[] compress(byte[] data)
            {
                throw new UnsupportedOperationException("compress");
            }
        };

        @Override
        public ExternalCompressor getCompressorForMethod(BlockCompressionMethod method, int arg)
        {
            return method == BlockCompressionMethod.RANS ? mRansCompressor : super.getCompressorForMethod(method, arg);
        }
    }

    // Gives htsjdk empty base qual blocks instead of decompressing them, so the decode fills every field except base
    // quals.
    private static class SkipBaseQualCompressorCache extends CompressorCache
    {
        private final CompressorCache mCompressorCache;
        private final List<Block> mBaseQualBlocks;

        SkipBaseQualCompressorCache(CompressorCache compressorCache, List<Block> baseQualBlocks)
        {
            mCompressorCache = compressorCache;
            mBaseQualBlocks = baseQualBlocks;
        }

        @Override
        public ExternalCompressor getCompressorForMethod(BlockCompressionMethod method, int arg)
        {
            ExternalCompressor compressor = mCompressorCache.getCompressorForMethod(method, arg);
            return new ExternalCompressor(method)
            {
                @Override
                public byte[] uncompress(byte[] data)
                {
                    for(Block block : mBaseQualBlocks)
                    {
                        // htsjdk passes each block's own compressed array, so matching by reference finds the base qual block
                        if(block.getCompressedContent() == data)
                        {
                            return new byte[block.getUncompressedContentSize()];
                        }
                    }
                    return compressor.uncompress(data);
                }

                // Won't be used because we don't write CRAMs via this code.
                @Override
                public byte[] compress(byte[] data)
                {
                    throw new UnsupportedOperationException("compress");
                }
            };
        }
    }
}
