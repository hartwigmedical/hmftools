package com.hartwig.hmftools.teal.telbam

import htsjdk.samtools.CRAMCRAIIndexer
import htsjdk.samtools.CRAMFileWriter
import htsjdk.samtools.SAMFileHeader
import htsjdk.samtools.SAMFileWriterFactory
import htsjdk.samtools.SAMRecord
import htsjdk.samtools.SAMSequenceDictionary
import htsjdk.samtools.SAMSequenceRecord
import htsjdk.samtools.SamReaderFactory
import htsjdk.samtools.cram.ref.ReferenceSource
import htsjdk.samtools.cram.structure.CRAMEncodingStrategy
import htsjdk.samtools.reference.FastaSequenceIndexCreator
import htsjdk.samtools.seekablestream.SeekableFileStream
import org.junit.Rule
import org.junit.rules.TemporaryFolder
import java.io.File
import java.io.FileOutputStream
import java.util.Random
import kotlin.test.Test
import kotlin.test.assertEquals

class BamProcessorTest
{
    @get:Rule
    val tempFolder = TemporaryFolder()

    private val refBases = createRefBases()
    private val header = createHeader()

    // In file order, each incomplete fragment's non-telomeric read comes before its telomeric read, so only a rescan finds it:
    // R's mate through its mate region, U's mate through the unmapped reads. N has no telomeric read.
    private val records = listOf(
        mappedRead("R", firstOfPair = false, "1", 100, "2", 500, refBases.substring(99, 119)),
        mappedRead("N", firstOfPair = true, "1", 300, "1", 400, refBases.substring(299, 319)),
        mappedRead("N", firstOfPair = false, "1", 400, "1", 300, refBases.substring(399, 419)),
        mappedRead("R", firstOfPair = true, "2", 500, "1", 100, TELOMERIC_BASES),
        unmappedRead("U", firstOfPair = false, refBases.substring(0, 20).reversed()),
        unmappedRead("U", firstOfPair = true, TELOMERIC_BASES))

    @Test
    fun testProcessBam()
    {
        val expected = records.filter { it.readName != "N" }
        assertEquals(toSortedSamStrings(expected), toSortedSamStrings(processBam(writeBam())))
        assertEquals(toSortedSamStrings(expected), toSortedSamStrings(processBam(writeCram())))
    }

    private fun processBam(bamFile: File): List<SAMRecord>
    {
        val telbamFile = File(tempFolder.root, bamFile.name + ".telbam.bam")
        // two threads give one reader thread, which reads the partitions in order
        val params = TelbamParams(
            bamFile = bamFile.path, refGenomeFile = writeReference().path, telbamFile = telbamFile.path, threadCount = 2)
        BamProcessor(params).processBam()
        return SamReaderFactory.makeDefault().open(telbamFile).use { reader -> reader.toList() }
    }

    private fun writeBam(): File
    {
        val bamFile = File(tempFolder.root, "test.bam")
        SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true, bamFile).use { writer ->
            records.forEach(writer::addAlignment)
        }
        return bamFile
    }

    private fun writeCram(): File
    {
        val cramFile = File(tempFolder.root, "test.cram")
        val encodingStrategy = CRAMEncodingStrategy().setMinimumSingleReferenceSliceSize(1).setReadsPerSlice(2).setSlicesPerContainer(1)
        FileOutputStream(cramFile).use { cramStream ->
            val writer = CRAMFileWriter(
                encodingStrategy, cramStream, null, true, ReferenceSource(writeReference()), header, cramFile.name)
            records.forEach(writer::addAlignment)
            writer.close()
        }
        SeekableFileStream(cramFile).use { cramStream ->
            FileOutputStream(File(cramFile.path + ".crai")).use { indexStream -> CRAMCRAIIndexer.writeIndex(cramStream, indexStream) }
        }
        return cramFile
    }

    private fun writeReference(): File
    {
        val fastaFile = File(tempFolder.root, "ref.fasta")
        if (!fastaFile.exists())
        {
            fastaFile.writeText(">1\n$refBases\n>2\n$refBases\n")
            FastaSequenceIndexCreator.create(fastaFile.toPath(), true)
        }
        return fastaFile
    }

    private fun mappedRead(
        name: String, firstOfPair: Boolean, contig: String, start: Int, mateContig: String, mateStart: Int, bases: String): SAMRecord
    {
        val record = pairedRead(name, firstOfPair, bases)
        record.referenceName = contig
        record.alignmentStart = start
        record.cigarString = "${bases.length}M"
        record.mappingQuality = 60
        record.mateReferenceName = mateContig
        record.mateAlignmentStart = mateStart
        record.inferredInsertSize = if (contig != mateContig) 0
            else if (start < mateStart) mateStart - start + bases.length else start - mateStart - bases.length
        record.readNegativeStrandFlag = !firstOfPair
        record.mateNegativeStrandFlag = firstOfPair
        return record
    }

    private fun unmappedRead(name: String, firstOfPair: Boolean, bases: String): SAMRecord
    {
        val record = pairedRead(name, firstOfPair, bases)
        record.readUnmappedFlag = true
        record.mateUnmappedFlag = true
        return record
    }

    private fun pairedRead(name: String, firstOfPair: Boolean, bases: String): SAMRecord
    {
        val record = SAMRecord(header)
        record.readName = name
        record.readPairedFlag = true
        record.firstOfPairFlag = firstOfPair
        record.secondOfPairFlag = !firstOfPair
        record.readString = bases
        record.baseQualities = ByteArray(bases.length) { i -> (i % 30 + 10).toByte() }
        return record
    }

    companion object
    {
        private const val REF_LENGTH = 1000
        private const val TELOMERIC_BASES = "TTAGGGTTAGGGTTAGGGTT"

        private fun toSortedSamStrings(records: List<SAMRecord>): List<String>
        {
            return records.map { it.samString }.sorted()
        }

        private fun createRefBases(): String
        {
            val random = Random(1)
            return (0 until REF_LENGTH).map { "ACGT"[random.nextInt(4)] }.joinToString("")
        }

        private fun createHeader(): SAMFileHeader
        {
            val header = SAMFileHeader(SAMSequenceDictionary(listOf(SAMSequenceRecord("1", REF_LENGTH), SAMSequenceRecord("2", REF_LENGTH))))
            header.sortOrder = SAMFileHeader.SortOrder.coordinate
            return header
        }
    }
}
