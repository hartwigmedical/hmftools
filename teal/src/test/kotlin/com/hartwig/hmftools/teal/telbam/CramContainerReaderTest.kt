package com.hartwig.hmftools.teal.telbam

import htsjdk.samtools.CRAMCRAIIndexer
import htsjdk.samtools.CRAMFileWriter
import htsjdk.samtools.SAMFileHeader
import htsjdk.samtools.SAMRecord
import htsjdk.samtools.SAMSequenceDictionary
import htsjdk.samtools.SAMSequenceRecord
import htsjdk.samtools.SamReaderFactory
import htsjdk.samtools.cram.io.ITF8
import htsjdk.samtools.cram.ref.ReferenceSource
import htsjdk.samtools.cram.structure.CRAMEncodingStrategy
import htsjdk.samtools.cram.structure.CompressionHeaderEncodingMap
import htsjdk.samtools.cram.structure.DataSeries
import htsjdk.samtools.cram.structure.EncodingDescriptor
import htsjdk.samtools.cram.structure.EncodingID
import htsjdk.samtools.reference.FastaSequenceIndexCreator
import htsjdk.samtools.seekablestream.SeekableFileStream
import org.junit.Rule
import org.junit.rules.TemporaryFolder
import java.io.File
import java.io.FileOutputStream
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertEquals

class CramContainerReaderTest
{
    @get:Rule
    val tempFolder = TemporaryFolder()

    private val refBases = Random(1).let { random -> String(CharArray(REF_LENGTH) { "ACGT"[random.nextInt(4)] }) }
    private val header = SAMFileHeader(SAMSequenceDictionary(listOf(SAMSequenceRecord("1", REF_LENGTH))))
        .apply { sortOrder = SAMFileHeader.SortOrder.coordinate }

    // two records per container: A pair, B pair, unmapped U pair
    private val records = listOf(
        createMappedRecord("A", firstOfPair = true, start = 100, mateStart = 300, bases = TELOMERIC_BASES),
        createMappedRecord("A", firstOfPair = false, start = 300, mateStart = 100, bases = refBases.substring(299, 319)),
        createMappedRecord("B", firstOfPair = true, start = 500, mateStart = 700, bases = refBases.substring(499, 519)),
        createMappedRecord("B", firstOfPair = false, start = 700, mateStart = 500, bases = refBases.substring(699, 719)),
        createUnmappedRecord("U", firstOfPair = true),
        createUnmappedRecord("U", firstOfPair = false))

    @Test
    fun testRead()
    {
        val cramFile = writeCram()
        assertEquals(toSamStrings(readWithHtsjdk(cramFile)), toSamStrings(readAll(cramFile) { reader, span, action -> reader.read(span, action) }))
    }

    @Test
    fun testReadWithoutBaseQuals()
    {
        val cramFile = writeCram()
        val expected = readWithHtsjdk(cramFile).onEach { it.baseQualities = SAMRecord.NULL_QUALS }
        assertEquals(toSamStrings(expected), toSamStrings(readAll(cramFile) { reader, span, action -> reader.readWithoutBaseQuals(span, action) }))
    }

    @Test
    fun testReadWithoutBaseQualsSharedBlock()
    {
        // base quals share the read name block, so skipping them would corrupt the read names
        val cramFile = writeCram(baseQualsShareBlockWith = DataSeries.RN_ReadName)
        val expected = readWithHtsjdk(cramFile).onEach { it.baseQualities = SAMRecord.NULL_QUALS }
        assertEquals(toSamStrings(expected), toSamStrings(readAll(cramFile) { reader, span, action -> reader.readWithoutBaseQuals(span, action) }))
    }

    @Test
    fun testReadFiltered()
    {
        // as in Teal: a telomeric read adds its name in the action, and a later record with that name then passes the filter.
        // So A's non-telomeric mate in the same container passes, B's container fails without decoding base quals.
        val cramFile = writeCram()
        val acceptedNames = HashSet<String>()
        val recordsSeenWithBaseQuals = ArrayList<String>()
        val filter = { record: SAMRecord ->
            if (record.baseQualities.isNotEmpty())
            {
                recordsSeenWithBaseQuals.add(record.readName)
            }
            record.readString.contains("TTAGGGTTAGGG") || record.readName in acceptedNames
        }

        val accepted = readAll(cramFile) { reader, span, action ->
            reader.readFiltered(span, filter) { record -> acceptedNames.add(record.readName); action(record) }
        }

        assertEquals(toSamStrings(readWithHtsjdk(cramFile).filter { it.readName == "A" }), toSamStrings(accepted))
        assertEquals(listOf("A", "A"), recordsSeenWithBaseQuals)
    }

    @Test
    fun testSplit()
    {
        val cramFile = writeCram()
        assertEquals(3, CramContainerSpan.split(cramFile, { true }, 1).size)
        assertEquals(2, CramContainerSpan.split(cramFile, { true }, 2).size)

        val unmappedSpans = CramContainerSpan.split(cramFile, { it.sequenceId == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX }, 100)
        val unmappedRecords = ArrayList<SAMRecord>()
        CramContainerReader(cramFile, ReferenceSource(writeReference())).use { reader ->
            unmappedSpans.forEach { reader.read(it) { record -> unmappedRecords.add(record) } }
        }
        assertEquals(listOf("U", "U"), unmappedRecords.map { it.readName })
    }

    private fun readAll(cramFile: File, read: (CramContainerReader, CramContainerSpan, (SAMRecord) -> Unit) -> Unit): List<SAMRecord>
    {
        val result = ArrayList<SAMRecord>()
        CramContainerReader(cramFile, ReferenceSource(writeReference())).use { reader ->
            CramContainerSpan.split(cramFile, { true }, 1).forEach { read(reader, it) { record -> result.add(record) } }
        }
        return result
    }

    private fun readWithHtsjdk(cramFile: File): List<SAMRecord>
    {
        return SamReaderFactory.makeDefault().referenceSequence(writeReference()).open(cramFile).use { it.toList() }
    }

    private fun toSamStrings(records: List<SAMRecord>): List<String>
    {
        return records.map { it.samString }
    }

    private fun writeCram(baseQualsShareBlockWith: DataSeries? = null): File
    {
        val encodingStrategy = CRAMEncodingStrategy()
            .setMinimumSingleReferenceSliceSize(1)
            .setReadsPerSlice(RECORDS_PER_CONTAINER)
            .setSlicesPerContainer(1)
        if (baseQualsShareBlockWith != null)
        {
            val encodingMap = CompressionHeaderEncodingMap(encodingStrategy)
            encodingMap.putExternalEncoding(DataSeries.QS_QualityScore,
                EncodingDescriptor(EncodingID.EXTERNAL, ITF8.writeUnsignedITF8(baseQualsShareBlockWith.externalBlockContentId)),
                encodingMap.getBestExternalCompressor(ByteArray(0), encodingStrategy))
            encodingStrategy.setCustomCompressionHeaderEncodingMap(encodingMap)
        }

        val cramFile = File(tempFolder.root, "test.cram")
        FileOutputStream(cramFile).use { cramStream ->
            val writer = CRAMFileWriter(encodingStrategy, cramStream, null, true, ReferenceSource(writeReference()), header, cramFile.name)
            records.forEach { writer.addAlignment(it) }
            writer.close()
        }
        SeekableFileStream(cramFile).use { cramStream ->
            FileOutputStream(File(tempFolder.root, "test.cram.crai")).use { CRAMCRAIIndexer.writeIndex(cramStream, it) }
        }
        return cramFile
    }

    private fun writeReference(): File
    {
        val fastaFile = File(tempFolder.root, "ref.fasta")
        if (!fastaFile.exists())
        {
            fastaFile.writeText(">1\n$refBases\n")
            FastaSequenceIndexCreator.create(fastaFile.toPath(), true)
        }
        return fastaFile
    }

    private fun createMappedRecord(name: String, firstOfPair: Boolean, start: Int, mateStart: Int, bases: String): SAMRecord
    {
        val record = createPairedRecord(name, firstOfPair, bases)
        record.referenceName = "1"
        record.alignmentStart = start
        record.cigarString = "${bases.length}M"
        record.mappingQuality = 60
        record.mateReferenceName = "1"
        record.mateAlignmentStart = mateStart
        record.inferredInsertSize = if (start < mateStart) mateStart - start + bases.length else start - mateStart - bases.length
        record.mateNegativeStrandFlag = firstOfPair
        record.readNegativeStrandFlag = !firstOfPair
        return record
    }

    private fun createUnmappedRecord(name: String, firstOfPair: Boolean): SAMRecord
    {
        val record = createPairedRecord(name, firstOfPair, refBases.substring(0, 20).reversed())
        record.readUnmappedFlag = true
        record.mateUnmappedFlag = true
        return record
    }

    private fun createPairedRecord(name: String, firstOfPair: Boolean, bases: String): SAMRecord
    {
        val record = SAMRecord(header)
        record.readName = name
        record.readPairedFlag = true
        record.firstOfPairFlag = firstOfPair
        record.secondOfPairFlag = !firstOfPair
        record.readString = bases
        record.baseQualities = ByteArray(bases.length) { (it % 30 + 10).toByte() }
        record.setAttribute("XX", "tag")
        return record
    }

    companion object
    {
        private const val REF_LENGTH = 1000
        private const val RECORDS_PER_CONTAINER = 2
        private const val TELOMERIC_BASES = "TTAGGGTTAGGGTTAGGGTT"
    }
}
