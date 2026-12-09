package com.hartwig.hmftools.teal.telbam

import htsjdk.samtools.SAMFileHeader
import htsjdk.samtools.SAMRecord
import htsjdk.samtools.ValidationStringency
import htsjdk.samtools.cram.build.CRAMReferenceRegion
import htsjdk.samtools.cram.build.CramIO
import htsjdk.samtools.cram.common.CRAMVersion
import htsjdk.samtools.cram.compression.ExternalCompressor
import htsjdk.samtools.cram.io.ITF8
import htsjdk.samtools.cram.ref.CRAMReferenceSource
import htsjdk.samtools.cram.structure.CompressorCache
import htsjdk.samtools.cram.structure.Container
import htsjdk.samtools.cram.structure.DataSeries
import htsjdk.samtools.cram.structure.EncodingDescriptor
import htsjdk.samtools.cram.structure.EncodingID
import htsjdk.samtools.cram.structure.block.Block
import htsjdk.samtools.cram.structure.block.BlockCompressionMethod
import htsjdk.samtools.seekablestream.SeekableFileStream
import java.io.Closeable
import java.io.File
import java.nio.ByteBuffer

class CramContainerReader(cramFile: File, referenceSource: CRAMReferenceSource) : Closeable
{
    private val stream = SeekableFileStream(cramFile)
    private val version: CRAMVersion = CramIO.readCramHeader(stream).cramVersion
    private val header: SAMFileHeader = Container.readSAMFileHeaderContainer(version, stream, cramFile.path)
    private val referenceRegion = CRAMReferenceRegion(referenceSource, header.sequenceDictionary)
    private val compressorCache = CompressorCache()

    fun read(span: CramContainerSpan, action: (SAMRecord) -> Unit)
    {
        for (offset in span.containerOffsets)
        {
            decode(readContainer(offset)).forEach(action)
        }
    }

    // Read records without base quals decoded. Significantly faster.
    fun readWithoutBaseQuals(span: CramContainerSpan, action: (SAMRecord) -> Unit)
    {
        for (offset in span.containerOffsets)
        {
            val container = readContainer(offset)
            val records = decodeWithoutBaseQuals(container) ?: decode(container).onEach { it.baseQualities = SAMRecord.NULL_QUALS }
            records.forEach(action)
        }
    }

    // Passes each record that passes the filter to the action, in order, with base quals. The filter must not depend on base quals.
    fun readFiltered(span: CramContainerSpan, filter: (SAMRecord) -> Boolean, action: (SAMRecord) -> Unit)
    {
        for (offset in span.containerOffsets)
        {
            val container = readContainer(offset)
            val recordsWithoutBaseQuals = decodeWithoutBaseQuals(container)
            if (recordsWithoutBaseQuals == null || recordsWithoutBaseQuals.any(filter))
            {
                for (record in decode(container))
                {
                    if (filter(record))
                    {
                        action(record)
                    }
                }
            }
        }
    }

    override fun close()
    {
        stream.close()
    }

    private fun readContainer(offset: Long): Container
    {
        stream.seek(offset)
        return Container(version, stream, offset)
    }

    private fun decode(container: Container): List<SAMRecord>
    {
        return container.getSAMRecords(ValidationStringency.LENIENT, referenceRegion, compressorCache, header)
    }

    private fun decodeWithoutBaseQuals(container: Container): List<SAMRecord>?
    {
        val baseQualBlocks = getBaseQualBlocks(container) ?: return null
        val skipBaseQualCache = SkipBaseQualCompressorCache(compressorCache, baseQualBlocks)
        return container.getSAMRecords(ValidationStringency.LENIENT, referenceRegion, skipBaseQualCache, header)
            .onEach { it.baseQualities = SAMRecord.NULL_QUALS }
    }

    private class SkipBaseQualCompressorCache(
        private val compressorCache: CompressorCache, private val baseQualBlocks: List<Block>) : CompressorCache()
    {
        override fun getCompressorForMethod(method: BlockCompressionMethod, arg: Int): ExternalCompressor
        {
            val compressor = compressorCache.getCompressorForMethod(method, arg)
            return object : ExternalCompressor(method)
            {
                override fun uncompress(data: ByteArray): ByteArray
                {
                    // htsjdk passes each block's own compressed array, so matching by reference finds the base qual block
                    val baseQualBlock = baseQualBlocks.find { it.compressedContent === data }
                    return if (baseQualBlock == null)
                    {
                        compressor.uncompress(data)
                    }
                    else
                    {
                        // Return zeroes, downstream can't use base quals.
                        ByteArray(baseQualBlock.uncompressedContentSize)
                    }
                }

                override fun compress(data: ByteArray): ByteArray
                {
                    throw UnsupportedOperationException("compress")
                }
            }
        }
    }

    companion object
    {
        private fun getBaseQualBlocks(container: Container): List<Block>?
        {
            val compressionHeader = container.compressionHeader
            val encodingMap = compressionHeader.encodingMap
            val baseQualDescriptor = encodingMap.getEncodingDescriptorForDataSeries(DataSeries.QS_QualityScore) ?: return null
            if (baseQualDescriptor.encodingID != EncodingID.EXTERNAL)
            {
                return null
            }

            val contentId = ITF8.readUnsignedITF8(baseQualDescriptor.encodingParameters)
            val otherDescriptors = DataSeries.values()
                .filter { it != DataSeries.QS_QualityScore }
                .mapNotNull { encodingMap.getEncodingDescriptorForDataSeries(it) } + compressionHeader.tagEncodingMap.values
            if (otherDescriptors.any { contentId in getExternalContentIds(it) }
                || container.slices.any { it.embeddedReferenceContentID == contentId })
            {
                return null
            }
            return container.slices.mapNotNull { it.sliceBlocks.getExternalBlock(contentId) }
        }

        private fun getExternalContentIds(descriptor: EncodingDescriptor): List<Int>
        {
            return getExternalContentIds(descriptor.encodingID, ByteBuffer.wrap(descriptor.encodingParameters))
        }

        private fun getExternalContentIds(encodingId: EncodingID, params: ByteBuffer): List<Int>
        {
            return when (encodingId)
            {
                EncodingID.EXTERNAL -> listOf(ITF8.readUnsignedITF8(params))
                EncodingID.BYTE_ARRAY_STOP ->
                {
                    params.get()
                    listOf(ITF8.readUnsignedITF8(params))
                }
                EncodingID.BYTE_ARRAY_LEN -> readNestedExternalContentIds(params) + readNestedExternalContentIds(params)
                EncodingID.NULL, EncodingID.GOLOMB, EncodingID.HUFFMAN, EncodingID.BETA, EncodingID.SUBEXPONENTIAL,
                EncodingID.GOLOMB_RICE, EncodingID.GAMMA -> emptyList()
            }
        }

        private fun readNestedExternalContentIds(params: ByteBuffer): List<Int>
        {
            val id = ITF8.readUnsignedITF8(params)
            val encodingId = EncodingID.values().find { it.id == id } ?: throw IllegalStateException("unknown CRAM encoding id: $id")
            val size = ITF8.readUnsignedITF8(params)
            val nestedParams = params.slice(params.position(), size)
            params.position(params.position() + size)
            return getExternalContentIds(encodingId, nestedParams)
        }
    }
}
