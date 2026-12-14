package com.hartwig.hmftools.common.bam.reader;

import static java.lang.String.format;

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

// Reads and decodes single CRAM containers by file offset.
final class CramContainerReader implements AutoCloseable
{
    private static final byte DEFAULT_BASE_QUAL = '?' - '!';

    private final SeekableFileStream mStream;
    private final CRAMVersion mVersion;
    private final SAMFileHeader mHeader;
    private final CRAMReferenceRegion mReferenceRegion;
    private final ValidationStringency mValidationStringency;
    private final CompressorCache mCompressorCache = new CompressorCache();

    CramContainerReader(
            File cramFile, CRAMReferenceSource referenceSource, ValidationStringency validationStringency,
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
        mReferenceRegion = refGenomeRegionFactory.apply(referenceSource, mHeader);
        mValidationStringency = validationStringency;
    }

    Container readContainer(long offset)
    {
        try
        {
            mStream.seek(offset);
        }
        catch(IOException e)
        {
            throw new UncheckedIOException("failed to seek CRAM container at offset " + offset, e);
        }
        return new Container(mVersion, mStream, offset);
    }

    record RecordsWithoutBaseQuals(
            Container container,
            int baseQualContentId,
            List<SAMRecord> records,
            List<BaseQualArray> baseQualArrays,
            boolean hasReadFeatureBaseQuals
    )
    {
    }

    record BaseQualArray(
            int sliceIndex,
            int offset,
            int length
    )
    {
    }

    // Decodes the container faster by leaving the base quals empty. Returns null if the base quals can't be skipped safely.
    // Also returns contextual information so the base quals can be filled in later with fillBaseQuals().
    @Nullable RecordsWithoutBaseQuals decodeWithoutBaseQuals(Container container)
    {
        // If the base quals aren't in their own block, then can't safely decode without them.
        Integer baseQualContentId = getBaseQualContentId(container);
        if(baseQualContentId == null)
        {
            return null;
        }

        List<Slice> slices = container.getSlices();
        List<Block> baseQualBlocks = slices.stream()
                .map(slice -> slice.getSliceBlocks().getExternalBlock(baseQualContentId))
                .filter(Objects::nonNull)
                .toList();
        CompressorCache skipBaseQualCache = new SkipBaseQualCompressorCache(mCompressorCache, baseQualBlocks);

        int recordCount = container.getContainerHeader().getNumberOfRecords();
        List<SAMRecord> records = new ArrayList<>(recordCount);
        List<BaseQualArray> baseQualArrays = new ArrayList<>(recordCount);
        boolean hasReadFeatureBaseQuals = false;
        for(int sliceIndex = 0; sliceIndex < slices.size(); ++sliceIndex)
        {
            Slice slice = slices.get(sliceIndex);
            List<CRAMCompressionRecord> cramRecords = slice.deserializeCRAMRecords(skipBaseQualCache, mValidationStringency);

            int offset = 0;
            for(CRAMCompressionRecord cramRecord : cramRecords)
            {
                int readFeatureBaseQualCount = countReadFeatureBaseQuals(cramRecord);
                offset += readFeatureBaseQualCount;
                if(hasBaseQualArray(cramRecord))
                {
                    baseQualArrays.add(new BaseQualArray(sliceIndex, offset, cramRecord.getReadLength()));
                    offset += cramRecord.getReadLength();
                }
                else
                {
                    baseQualArrays.add(null);
                    hasReadFeatureBaseQuals |= readFeatureBaseQualCount > 0 || hasReadFeatureScores(cramRecord);
                }
            }
            checkBaseQualBlockSize(container, sliceIndex, baseQualContentId, offset);

            slice.normalizeCRAMRecords(cramRecords, mReferenceRegion);
            for(CRAMCompressionRecord cramRecord : cramRecords)
            {
                SAMRecord record = cramRecord.toSAMRecord(mHeader);
                record.setValidationStringency(mValidationStringency);
                record.setBaseQualities(SAMRecord.NULL_QUALS);
                records.add(record);
            }
        }
        return new RecordsWithoutBaseQuals(container, baseQualContentId, records, baseQualArrays, hasReadFeatureBaseQuals);
    }

    void fillBaseQuals(RecordsWithoutBaseQuals decoded, List<Integer> recordIndices)
    {
        if(decoded.hasReadFeatureBaseQuals())
        {
            fillBaseQualsFromFullDecode(decoded, recordIndices);
            return;
        }

        List<Slice> slices = decoded.container().getSlices();
        byte[][] baseQualBlockContents = new byte[slices.size()][];
        for(int recordIndex : recordIndices)
        {
            BaseQualArray baseQualArray = decoded.baseQualArrays().get(recordIndex);
            byte[] baseQuals = SAMRecord.NULL_QUALS;
            if(baseQualArray != null && baseQualArray.length() > 0)
            {
                int sliceIndex = baseQualArray.sliceIndex();
                if(baseQualBlockContents[sliceIndex] == null)
                {
                    baseQualBlockContents[sliceIndex] = decompressBaseQualBlock(decoded, sliceIndex);
                }
                baseQuals = resolveStoredBaseQuals(baseQualBlockContents[sliceIndex], baseQualArray);
            }
            decoded.records().get(recordIndex).setBaseQualities(baseQuals);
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
    }

    private void fillBaseQualsFromFullDecode(RecordsWithoutBaseQuals decoded, List<Integer> recordIndices)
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

    private byte[] decompressBaseQualBlock(RecordsWithoutBaseQuals decoded, int sliceIndex)
    {
        Slice slice = decoded.container().getSlices().get(sliceIndex);
        Block block = slice.getSliceBlocks().getExternalBlock(decoded.baseQualContentId());
        byte[] content = block.getUncompressedContent(mCompressorCache);
        if(content.length != block.getUncompressedContentSize())
        {
            throw new IllegalStateException(format(
                    "CRAM container at offset %d slice %d has base qual block of %d bytes, expected %d",
                    decoded.container().getContainerByteOffset(), sliceIndex, content.length, block.getUncompressedContentSize()));
        }
        return content;
    }

    private static byte[] resolveStoredBaseQuals(byte[] baseQualBlockContent, BaseQualArray baseQualArray)
    {
        byte[] baseQuals = Arrays.copyOfRange(
                baseQualBlockContent, baseQualArray.offset(), baseQualArray.offset() + baseQualArray.length());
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

    private static boolean hasBaseQualArray(CRAMCompressionRecord cramRecord)
    {
        if(cramRecord.isSegmentUnmapped())
        {
            return !cramRecord.isUnknownBases() && cramRecord.isForcePreserveQualityScores();
        }
        return cramRecord.isForcePreserveQualityScores();
    }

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

    private static void checkBaseQualBlockSize(Container container, int sliceIndex, int baseQualContentId, int baseQualLength)
    {
        Block block = container.getSlices().get(sliceIndex).getSliceBlocks().getExternalBlock(baseQualContentId);
        int blockSize = block != null ? block.getUncompressedContentSize() : 0;
        if(blockSize != baseQualLength)
        {
            throw new IllegalStateException(format(
                    "CRAM container at offset %d slice %d records use %d base qual bytes, but the block has %d",
                    container.getContainerByteOffset(), sliceIndex, baseQualLength, blockSize));
        }
    }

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
