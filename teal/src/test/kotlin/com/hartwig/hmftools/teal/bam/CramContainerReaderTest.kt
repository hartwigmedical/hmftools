package com.hartwig.hmftools.teal.bam

import com.hartwig.hmftools.teal.bam.TestBamFiles.TELOMERIC_BASES
import com.hartwig.hmftools.teal.bam.TestBamFiles.containersOf
import com.hartwig.hmftools.teal.bam.TestBamFiles.mappedRead
import com.hartwig.hmftools.teal.bam.TestBamFiles.readWithHtsjdk
import com.hartwig.hmftools.teal.bam.TestBamFiles.refBases
import com.hartwig.hmftools.teal.bam.TestBamFiles.toSamStrings
import com.hartwig.hmftools.teal.bam.TestBamFiles.unmappedRead
import com.hartwig.hmftools.teal.bam.TestBamFiles.writeCram
import com.hartwig.hmftools.teal.bam.TestBamFiles.writeReference
import htsjdk.samtools.CRAMCRAIIndexer
import htsjdk.samtools.SAMRecord
import htsjdk.samtools.ValidationStringency
import htsjdk.samtools.cram.io.ITF8
import htsjdk.samtools.cram.ref.ReferenceSource
import htsjdk.samtools.cram.structure.CRAMEncodingStrategy
import htsjdk.samtools.cram.structure.CompressionHeaderEncodingMap
import htsjdk.samtools.cram.structure.DataSeries
import htsjdk.samtools.cram.structure.EncodingDescriptor
import htsjdk.samtools.cram.structure.EncodingID
import org.junit.Rule
import org.junit.rules.TemporaryFolder
import java.io.File
import kotlin.test.Test
import kotlin.test.assertEquals

class CramContainerReaderTest
{
    @get:Rule
    val tempFolder = TemporaryFolder()

    // two records per container: A pair, B pair, unmapped U pair
    private val records = listOf(
        mappedRead("A", true, "1", 100, "1", 300, TELOMERIC_BASES),
        mappedRead("A", false, "1", 300, "1", 100, refBases(300)),
        mappedRead("B", true, "1", 500, "1", 700, refBases(500)),
        mappedRead("B", false, "1", 700, "1", 500, refBases(700)),
        unmappedRead("U", true, refBases(1).reversed()),
        unmappedRead("U", false, refBases(1).reversed()))

    @Test
    fun testReadWithoutBaseQuals()
    {
        val cramFile = writeCram(tempFolder.root, records, containersOf(2))
        val expected = readWithHtsjdk(tempFolder.root, cramFile).onEach { it.baseQualities = SAMRecord.NULL_QUALS }
        assertEquals(toSamStrings(expected), toSamStrings(readAllContainers(cramFile, CramContainerReader::readWithoutBaseQuals)))
    }

    @Test
    fun testReadWithoutBaseQualsSharedBlock()
    {
        // base quals share the read name block, so skipping them would corrupt the read names
        val cramFile = writeCram(tempFolder.root, records, baseQualsSharingBlock(DataSeries.RN_ReadName))
        val expected = readWithHtsjdk(tempFolder.root, cramFile).onEach { it.baseQualities = SAMRecord.NULL_QUALS }
        assertEquals(toSamStrings(expected), toSamStrings(readAllContainers(cramFile, CramContainerReader::readWithoutBaseQuals)))
    }

    @Test
    fun testReadFiltered()
    {
        // A's non-telomeric mate in the same container passes, B's and U's containers fail without decoding base quals
        val cramFile = writeCram(tempFolder.root, records, containersOf(2))
        val recordsSeenWithBaseQuals = ArrayList<String>()
        val accepted = readTelomericFragments(cramFile, recordsSeenWithBaseQuals)

        assertEquals(toSamStrings(readFragmentWithHtsjdk(cramFile, "A")), toSamStrings(accepted))
        assertEquals(listOf("A", "A"), recordsSeenWithBaseQuals)
    }

    @Test
    fun testReadFilteredSharedBlock()
    {
        // base quals can't be skipped, so every container is decoded with them
        val cramFile = writeCram(tempFolder.root, records, baseQualsSharingBlock(DataSeries.RN_ReadName))
        val recordsSeenWithBaseQuals = ArrayList<String>()
        val accepted = readTelomericFragments(cramFile, recordsSeenWithBaseQuals)

        assertEquals(toSamStrings(readFragmentWithHtsjdk(cramFile, "A")), toSamStrings(accepted))
        assertEquals(listOf("A", "A", "B", "B", "U", "U"), recordsSeenWithBaseQuals)
    }

    @Test
    fun testReadFilteredAll()
    {
        val cramFile = writeCram(tempFolder.root, records, containersOf(2))
        val expected = readWithHtsjdk(tempFolder.root, cramFile)
        assertEquals(toSamStrings(expected), toSamStrings(readAllContainers(cramFile) { reader, offset, consumer ->
            reader.readFiltered(offset, { true }, consumer) }))
    }

    // reads as Teal does: a telomeric read adds its name in the consumer, and a later record with that name then passes the filter
    private fun readTelomericFragments(cramFile: File, recordsSeenWithBaseQuals: MutableList<String>): List<SAMRecord>
    {
        val acceptedNames = HashSet<String>()
        val filter = { record: SAMRecord ->
            if (record.baseQualities.isNotEmpty())
            {
                recordsSeenWithBaseQuals.add(record.readName)
            }
            record.readString.contains("TTAGGGTTAGGG") || record.readName in acceptedNames
        }
        return readAllContainers(cramFile) { reader, offset, consumer ->
            reader.readFiltered(offset, filter) { record -> acceptedNames.add(record.readName); consumer(record) }
        }
    }

    private fun readFragmentWithHtsjdk(cramFile: File, readName: String): List<SAMRecord>
    {
        return readWithHtsjdk(tempFolder.root, cramFile).filter { it.readName == readName }
    }

    private fun readAllContainers(
        cramFile: File, readContainer: (CramContainerReader, Long, (SAMRecord) -> Unit) -> Unit): List<SAMRecord>
    {
        val records = ArrayList<SAMRecord>()
        createReader(cramFile).use { reader ->
            containerOffsets(cramFile).forEach { offset -> readContainer(reader, offset) { records.add(it) } }
        }
        return records
    }

    private fun containerOffsets(cramFile: File): List<Long>
    {
        return File(cramFile.path + ".crai").inputStream().use { indexStream ->
            CRAMCRAIIndexer.readIndex(indexStream).craiEntries.map { it.containerStartByteOffset }.distinct().sorted()
        }
    }

    private fun createReader(cramFile: File): CramContainerReader
    {
        return CramContainerReader(cramFile, ReferenceSource(writeReference(tempFolder.root)), ValidationStringency.STRICT)
    }

    private fun baseQualsSharingBlock(baseQualsShareBlockWith: DataSeries): CRAMEncodingStrategy
    {
        val encodingStrategy = containersOf(2)
        val encodingMap = CompressionHeaderEncodingMap(encodingStrategy)
        encodingMap.putExternalEncoding(
            DataSeries.QS_QualityScore,
            EncodingDescriptor(EncodingID.EXTERNAL, ITF8.writeUnsignedITF8(baseQualsShareBlockWith.externalBlockContentId)),
            encodingMap.getBestExternalCompressor(ByteArray(0), encodingStrategy))
        encodingStrategy.setCustomCompressionHeaderEncodingMap(encodingMap)
        return encodingStrategy
    }
}
