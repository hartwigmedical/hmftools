package com.hartwig.hmftools.common.bam;

import java.io.Closeable;
import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.ByteBuffer;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.function.Consumer;
import java.util.function.Function;
import java.util.function.Predicate;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;
import htsjdk.samtools.cram.build.CramIO;
import htsjdk.samtools.cram.common.CRAMVersion;
import htsjdk.samtools.cram.compression.ExternalCompressor;
import htsjdk.samtools.cram.io.ITF8;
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

public class CramContainerReader implements Closeable
{
    private final SeekableFileStream mStream;
    private final CRAMVersion mVersion;
    private final SAMFileHeader mHeader;
    private final CRAMReferenceRegion mReferenceRegion;
    private final CompressorCache mCompressorCache = new CompressorCache();

    public CramContainerReader(File cramFile, Function<SAMFileHeader, CRAMReferenceRegion> referenceRegionFactory)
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
        mReferenceRegion = referenceRegionFactory.apply(mHeader);
    }

    public void read(CramContainerSpan span, Consumer<SAMRecord> action)
    {
        for(long offset : span.containerOffsets())
        {
            decode(readContainer(offset)).forEach(action);
        }
    }

    // Read records without base quals decoded. Significantly faster.
    public void readWithoutBaseQuals(CramContainerSpan span, Consumer<SAMRecord> action)
    {
        for(long offset : span.containerOffsets())
        {
            Container container = readContainer(offset);
            List<SAMRecord> records = decodeWithoutBaseQuals(container);
            if(records == null)
            {
                records = decode(container);
                records.forEach(record -> record.setBaseQualities(SAMRecord.NULL_QUALS));
            }
            records.forEach(action);
        }
    }

    // Passes each record that passes the filter to the action, in order, with base quals. The filter must not depend on base quals.
    public void readFiltered(CramContainerSpan span, Predicate<SAMRecord> filter, Consumer<SAMRecord> action)
    {
        for(long offset : span.containerOffsets())
        {
            Container container = readContainer(offset);
            List<SAMRecord> recordsWithoutBaseQuals = decodeWithoutBaseQuals(container);
            if(recordsWithoutBaseQuals == null || recordsWithoutBaseQuals.stream().anyMatch(filter))
            {
                for(SAMRecord record : decode(container))
                {
                    if(filter.test(record))
                    {
                        action.accept(record);
                    }
                }
            }
        }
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

    private Container readContainer(long offset)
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

    private List<SAMRecord> decode(Container container)
    {
        return container.getSAMRecords(ValidationStringency.LENIENT, mReferenceRegion, mCompressorCache, mHeader);
    }

    @Nullable
    private List<SAMRecord> decodeWithoutBaseQuals(Container container)
    {
        List<Block> baseQualBlocks = getBaseQualBlocks(container);
        if(baseQualBlocks == null)
        {
            return null;
        }

        CompressorCache skipBaseQualCache = new SkipBaseQualCompressorCache(mCompressorCache, baseQualBlocks);
        List<SAMRecord> records = container.getSAMRecords(ValidationStringency.LENIENT, mReferenceRegion, skipBaseQualCache, mHeader);
        records.forEach(record -> record.setBaseQualities(SAMRecord.NULL_QUALS));
        return records;
    }

    @Nullable
    private static List<Block> getBaseQualBlocks(Container container)
    {
        CompressionHeader compressionHeader = container.getCompressionHeader();
        EncodingDescriptor baseQualDescriptor = compressionHeader.getEncodingMap().getEncodingDescriptorForDataSeries(DataSeries.QS_QualityScore);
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
            List<Integer> contentIds = getExternalContentIds(descriptor.getEncodingID(), ByteBuffer.wrap(descriptor.getEncodingParameters()));
            return contentIds == null || contentIds.contains(contentId);
        });
        if(isShared || container.getSlices().stream().anyMatch(slice -> slice.getEmbeddedReferenceContentID() == contentId))
        {
            return null;
        }

        List<Block> baseQualBlocks = new ArrayList<>();
        for(Slice slice : container.getSlices())
        {
            Block block = slice.getSliceBlocks().getExternalBlock(contentId);
            if(block != null)
            {
                baseQualBlocks.add(block);
            }
        }
        return baseQualBlocks;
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

                @Override
                public byte[] compress(byte[] data)
                {
                    throw new UnsupportedOperationException("compress");
                }
            };
        }
    }
}
