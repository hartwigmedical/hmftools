package com.hartwig.hmftools.teal.bam

import com.hartwig.hmftools.teal.bam.TestBamFiles.TELOMERIC_BASES
import com.hartwig.hmftools.teal.bam.TestBamFiles.baseQualsSharingBlock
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
import htsjdk.samtools.cram.ref.ReferenceSource
import htsjdk.samtools.cram.structure.Container
import htsjdk.samtools.cram.structure.DataSeries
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
    fun testDecodeWithoutBaseQuals()
    {
        val cramFile = writeCram(tempFolder.root, records, containersOf(2))
        val expected = readWithHtsjdk(tempFolder.root, cramFile).onEach { it.baseQualities = SAMRecord.NULL_QUALS }
        val decoded = decodeEachContainer(cramFile, CramContainerReader::decodeWithoutBaseQuals).flatMap { it!! }
        assertEquals(toSamStrings(expected), toSamStrings(decoded))
    }

    @Test
    fun testDecodeWithoutBaseQualsSharedBlock()
    {
        // base quals share the read name block, so skipping them would corrupt the read names
        val cramFile = writeCram(tempFolder.root, records, baseQualsSharingBlock(DataSeries.RN_ReadName))
        assertEquals(listOf(null, null, null), decodeEachContainer(cramFile, CramContainerReader::decodeWithoutBaseQuals))
    }

    @Test
    fun testDecode()
    {
        val cramFile = writeCram(tempFolder.root, records, containersOf(2))
        val decoded = decodeEachContainer(cramFile, CramContainerReader::decode).flatMap { it!! }
        assertEquals(toSamStrings(readWithHtsjdk(tempFolder.root, cramFile)), toSamStrings(decoded))
    }

    private fun decodeEachContainer(cramFile: File, decode: (CramContainerReader, Container) -> List<SAMRecord>?): List<List<SAMRecord>?>
    {
        return createReader(cramFile).use { reader ->
            containerOffsets(cramFile).map { offset -> decode(reader, reader.readContainer(offset)) }
        }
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
}
