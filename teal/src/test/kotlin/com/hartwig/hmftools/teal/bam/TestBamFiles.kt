package com.hartwig.hmftools.teal.bam

import htsjdk.samtools.CRAMCRAIIndexer
import htsjdk.samtools.CRAMContainerStreamWriter
import htsjdk.samtools.SAMFileHeader
import htsjdk.samtools.SAMFileWriterFactory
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
import java.io.File
import java.io.FileOutputStream
import java.util.Random

// Builds small coordinate-sorted BAM and CRAM files on a random reference genome with contigs 1 and 2, which share the same bases.
object TestBamFiles
{
    const val REF_LENGTH = 1000
    const val TELOMERIC_BASES = "TTAGGGTTAGGGTTAGGGTT"

    val REF_BASES: String = Random(1).let { random -> (0 until REF_LENGTH).map { "ACGT"[random.nextInt(4)] }.joinToString("") }

    val HEADER = SAMFileHeader(SAMSequenceDictionary(listOf(SAMSequenceRecord("1", REF_LENGTH), SAMSequenceRecord("2", REF_LENGTH))))
        .apply { sortOrder = SAMFileHeader.SortOrder.coordinate }

    fun refBases(start: Int, length: Int = 20): String = REF_BASES.substring(start - 1, start - 1 + length)

    fun writeReference(directory: File): File
    {
        val fastaFile = File(directory, "ref.fasta")
        if (!fastaFile.exists())
        {
            fastaFile.writeText(">1\n$REF_BASES\n>2\n$REF_BASES\n")
            FastaSequenceIndexCreator.create(fastaFile.toPath(), true)
        }
        return fastaFile
    }

    fun writeBam(directory: File, records: List<SAMRecord>): File
    {
        val bamFile = File(directory, "test.bam")
        SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(HEADER, true, bamFile).use { writer ->
            records.forEach(writer::addAlignment)
        }
        return bamFile
    }

    fun writeCram(directory: File, records: List<SAMRecord>, encodingStrategy: CRAMEncodingStrategy, fileName: String = "test.cram"): File
    {
        val cramFile = File(directory, fileName)
        // writes records in the given order, unchecked, so tests can build CRAMs that break their sort order
        FileOutputStream(cramFile).use { cramStream ->
            val writer = CRAMContainerStreamWriter(
                encodingStrategy, ReferenceSource(writeReference(directory)), HEADER, cramStream, null, cramFile.name)
            writer.writeHeader()
            records.forEach(writer::writeAlignment)
            writer.finish(true)
        }
        SeekableFileStream(cramFile).use { cramStream ->
            FileOutputStream(File(cramFile.path + ".crai")).use { indexStream -> CRAMCRAIIndexer.writeIndex(cramStream, indexStream) }
        }
        return cramFile
    }

    fun containersOf(recordsPerContainer: Int): CRAMEncodingStrategy
    {
        return CRAMEncodingStrategy().setMinimumSingleReferenceSliceSize(1).setReadsPerSlice(recordsPerContainer).setSlicesPerContainer(1)
    }

    // two records per container, with the base quals in the same external block as the given data series
    fun baseQualsSharingBlock(baseQualsShareBlockWith: DataSeries): CRAMEncodingStrategy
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

    fun readWithHtsjdk(directory: File, bamFile: File): List<SAMRecord>
    {
        return SamReaderFactory.makeDefault().referenceSequence(writeReference(directory)).open(bamFile).use { reader -> reader.toList() }
    }

    fun processorOf(filterWithoutBaseQuals: (SAMRecord) -> Boolean, consumer: (SAMRecord) -> Unit): RecordProcessor
    {
        return object : RecordProcessor
        {
            override fun filterWithoutBaseQuals(record: SAMRecord) = filterWithoutBaseQuals(record)

            override fun consume(record: SAMRecord) = consumer(record)
        }
    }

    fun toSamStrings(records: List<SAMRecord>): List<String> = records.map { it.samString }

    fun toSortedSamStrings(records: List<SAMRecord>): List<String> = toSamStrings(records).sorted()

    fun mappedRead(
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

    fun unmappedRead(name: String, firstOfPair: Boolean, bases: String): SAMRecord
    {
        val record = pairedRead(name, firstOfPair, bases)
        record.readUnmappedFlag = true
        record.mateUnmappedFlag = true
        return record
    }

    private fun pairedRead(name: String, firstOfPair: Boolean, bases: String): SAMRecord
    {
        val record = SAMRecord(HEADER)
        record.readName = name
        record.readPairedFlag = true
        record.firstOfPairFlag = firstOfPair
        record.secondOfPairFlag = !firstOfPair
        record.readString = bases
        record.baseQualities = ByteArray(bases.length) { i -> (i % 30 + 10).toByte() }
        record.setAttribute("XX", "tag")
        return record
    }
}
