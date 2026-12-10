package com.hartwig.hmftools.teal.telbam

import com.hartwig.hmftools.common.bam.SamRecordUtils
import com.hartwig.hmftools.teal.bam.TestBamFiles.TELOMERIC_BASES
import com.hartwig.hmftools.teal.bam.TestBamFiles.containersOf
import com.hartwig.hmftools.teal.bam.TestBamFiles.mappedRead
import com.hartwig.hmftools.teal.bam.TestBamFiles.refBases
import com.hartwig.hmftools.teal.bam.TestBamFiles.unmappedRead
import com.hartwig.hmftools.teal.bam.TestBamFiles.writeBam
import com.hartwig.hmftools.teal.bam.TestBamFiles.writeCram
import com.hartwig.hmftools.teal.bam.TestBamFiles.writeReference
import htsjdk.samtools.SAMRecord
import htsjdk.samtools.SamReaderFactory
import org.junit.Rule
import org.junit.rules.TemporaryFolder
import java.io.File
import kotlin.test.Test
import kotlin.test.assertEquals

class BamProcessorTest
{
    @get:Rule
    val tempFolder = TemporaryFolder()

    // In file order, each incomplete fragment's non-telomeric read comes before its telomeric read, so only a rescan finds it:
    // R's mate through its mate region, U's mate through the unmapped reads. N has no telomeric read.
    private val records = listOf(
        mappedRead("R", firstOfPair = false, "1", 100, "2", 500, refBases(100)),
        mappedRead("N", firstOfPair = true, "1", 300, "1", 400, refBases(300)),
        mappedRead("N", firstOfPair = false, "1", 400, "1", 300, refBases(400)),
        mappedRead("R", firstOfPair = true, "2", 500, "1", 100, TELOMERIC_BASES),
        unmappedRead("U", firstOfPair = false, refBases(1).reversed()),
        unmappedRead("U", firstOfPair = true, TELOMERIC_BASES))

    @Test
    fun testProcessBam()
    {
        val expected = records.filter { it.readName != "N" }
        assertEquals(toSortedSamStrings(expected), toSortedSamStrings(processBam(writeBam(tempFolder.root, records))))
        assertEquals(toSortedSamStrings(expected), toSortedSamStrings(processBam(writeCram(tempFolder.root, records, containersOf(2)))))
    }

    @Test
    fun testProcessBamConsensusReads()
    {
        // C's reads are telomeric consensus reads, which are left out
        val consensusRecords = listOf(
            mappedRead("T", firstOfPair = true, "1", 100, "1", 300, TELOMERIC_BASES),
            consensusRead(mappedRead("C", firstOfPair = true, "1", 200, "1", 400, TELOMERIC_BASES)),
            mappedRead("T", firstOfPair = false, "1", 300, "1", 100, refBases(300)),
            consensusRead(mappedRead("C", firstOfPair = false, "1", 400, "1", 200, TELOMERIC_BASES)))
        val expected = consensusRecords.filter { it.readName == "T" }
        val bamFile = writeBam(tempFolder.root, consensusRecords)
        val cramFile = writeCram(tempFolder.root, consensusRecords, containersOf(2))
        assertEquals(toSortedSamStrings(expected), toSortedSamStrings(processBam(bamFile)))
        assertEquals(toSortedSamStrings(expected), toSortedSamStrings(processBam(cramFile)))
    }

    @Test
    fun testProcessBamThreads()
    {
        // the reader threads stop before processBam returns, so none outlive it
        val threadsBefore = Thread.getAllStackTraces().keys
        processBam(writeBam(tempFolder.root, records))
        val newThreads = Thread.getAllStackTraces().keys - threadsBefore
        assertEquals(emptyList(), newThreads.filter { it.isAlive }.map { it.name })
    }

    private fun processBam(bamFile: File): List<SAMRecord>
    {
        val telbamFile = File(tempFolder.root, bamFile.name + ".telbam.bam")
        // two threads give one reader thread, which reads the partitions in order
        val params = TelbamParams(
            bamFile = bamFile.path, refGenomeFile = writeReference(tempFolder.root).path, telbamFile = telbamFile.path, threadCount = 2)
        BamProcessor(params).processBam()
        return SamReaderFactory.makeDefault().open(telbamFile).use { reader -> reader.toList() }
    }

    private fun consensusRead(record: SAMRecord): SAMRecord
    {
        record.setAttribute(SamRecordUtils.CONSENSUS_READ_ATTRIBUTE, "2;1")
        return record
    }

    private fun toSortedSamStrings(records: List<SAMRecord>): List<String>
    {
        return records.map { it.samString }.sorted()
    }
}
