package com.hartwig.hmftools.teal.bam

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

internal class CramContainerReader(
    cramFile: File,
    referenceSource: CRAMReferenceSource,
    private val validationStringency: ValidationStringency
) : Closeable
{
    private val stream = SeekableFileStream(cramFile)
    private val version: CRAMVersion = CramIO.readCramHeader(stream).cramVersion
    private val header: SAMFileHeader = Container.readSAMFileHeaderContainer(version, stream, cramFile.path)
    private val referenceRegion = CRAMReferenceRegion(referenceSource, header.sequenceDictionary)
    private val compressorCache = CompressorCache()

    // Decodes without base quals and filters. If any record passed, decodes again with base quals and consumes those that pass.
    fun readFiltered(containerOffset: Long, filterWithoutBaseQuals: (SAMRecord) -> Boolean, consumer: (SAMRecord) -> Unit)
    {
        val container = readContainer(containerOffset)
        val recordsWithoutBaseQuals = decodeWithoutBaseQuals(container)
        if (recordsWithoutBaseQuals == null || recordsWithoutBaseQuals.any(filterWithoutBaseQuals))
        {
            for (record in decode(container))
            {
                if (filterWithoutBaseQuals(record))
                {
                    consumer(record)
                }
            }
        }
    }

    fun readWithoutBaseQuals(containerOffset: Long, consumer: (SAMRecord) -> Unit)
    {
        val container = readContainer(containerOffset)
        val records = decodeWithoutBaseQuals(container)
            ?: decode(container).onEach { record -> record.baseQualities = SAMRecord.NULL_QUALS }
        records.forEach(consumer)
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
        return container.getSAMRecords(validationStringency, referenceRegion, compressorCache, header)
    }

    private fun decodeWithoutBaseQuals(container: Container): List<SAMRecord>?
    {
        val baseQualBlocks = getBaseQualBlocks(container) ?: return null
        val skipBaseQualCache = SkipBaseQualCompressorCache(compressorCache, baseQualBlocks)
        val records = container.getSAMRecords(validationStringency, referenceRegion, skipBaseQualCache, header)
        records.forEach { record -> record.baseQualities = SAMRecord.NULL_QUALS }
        return records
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
                    val baseQualBlock = baseQualBlocks.firstOrNull { block -> block.compressedContent === data }
                    return if (baseQualBlock != null) ByteArray(baseQualBlock.uncompressedContentSize) else compressor.uncompress(data)
                }

                // Won't be used because we don't write CRAMs via this code.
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
            val baseQualDescriptor = encodingMap.getEncodingDescriptorForDataSeries(DataSeries.QS_QualityScore)
            if (baseQualDescriptor == null || baseQualDescriptor.encodingID != EncodingID.EXTERNAL)
            {
                return null
            }

            val contentId = ITF8.readUnsignedITF8(baseQualDescriptor.encodingParameters)
            val otherDescriptors: List<EncodingDescriptor> = compressionHeader.tagEncodingMap.values +
                    DataSeries.entries.filter { it != DataSeries.QS_QualityScore }.mapNotNull { encodingMap.getEncodingDescriptorForDataSeries(it) }

            val isShared = otherDescriptors.any { descriptor ->
                val contentIds = getExternalContentIds(descriptor.encodingID, ByteBuffer.wrap(descriptor.encodingParameters))
                contentIds == null || contentId in contentIds
            }
            if (isShared || container.slices.any { slice -> slice.embeddedReferenceContentID == contentId })
            {
                return null
            }

            return container.slices.mapNotNull { slice -> slice.sliceBlocks.getExternalBlock(contentId) }
        }

        private fun getExternalContentIds(encodingId: EncodingID, params: ByteBuffer): List<Int>?
        {
            return when (encodingId)
            {
                EncodingID.EXTERNAL -> listOf(ITF8.readUnsignedITF8(params))
                EncodingID.BYTE_ARRAY_STOP ->
                {
                    params.get()
                    listOf(ITF8.readUnsignedITF8(params))
                }
                EncodingID.BYTE_ARRAY_LEN ->
                {
                    val lengthContentIds = readNestedExternalContentIds(params)
                    val valueContentIds = readNestedExternalContentIds(params)
                    if (lengthContentIds == null || valueContentIds == null) null else lengthContentIds + valueContentIds
                }
                EncodingID.NULL, EncodingID.GOLOMB, EncodingID.HUFFMAN, EncodingID.BETA, EncodingID.SUBEXPONENTIAL,
                EncodingID.GOLOMB_RICE, EncodingID.GAMMA -> emptyList()
            }
        }

        private fun readNestedExternalContentIds(params: ByteBuffer): List<Int>?
        {
            val id = ITF8.readUnsignedITF8(params)
            val size = ITF8.readUnsignedITF8(params)
            val nestedParams = params.slice(params.position(), size)
            params.position(params.position() + size)

            val encodingId = EncodingID.entries.firstOrNull { it.id == id }
            return if (encodingId != null) getExternalContentIds(encodingId, nestedParams) else null
        }
    }
}
