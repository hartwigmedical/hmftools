package com.hartwig.hmftools.teal.bam

import com.hartwig.hmftools.common.region.ChrBaseRegion
import com.hartwig.hmftools.teal.bam.TestBamFiles.containersOf
import com.hartwig.hmftools.teal.bam.TestBamFiles.mappedRead
import com.hartwig.hmftools.teal.bam.TestBamFiles.processorOf
import com.hartwig.hmftools.teal.bam.TestBamFiles.readWithHtsjdk
import com.hartwig.hmftools.teal.bam.TestBamFiles.refBases
import com.hartwig.hmftools.teal.bam.TestBamFiles.toSortedSamStrings
import com.hartwig.hmftools.teal.bam.TestBamFiles.unmappedRead
import com.hartwig.hmftools.teal.bam.TestBamFiles.writeBam
import com.hartwig.hmftools.teal.bam.TestBamFiles.writeCram
import com.hartwig.hmftools.teal.bam.TestBamFiles.writeReference
import htsjdk.samtools.QueryInterval
import htsjdk.samtools.SAMFormatException
import htsjdk.samtools.SAMRecord
import htsjdk.samtools.ValidationStringency
import htsjdk.samtools.cram.CRAIEntry
import htsjdk.samtools.cram.structure.CRAMEncodingStrategy
import org.junit.Rule
import org.junit.rules.TemporaryFolder
import java.io.File
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith

class ParallelBamReaderTest
{
    @get:Rule
    val tempFolder = TemporaryFolder()

    private val records = listOf(
        mappedRead("A", true, "1", 100, "1", 300, refBases(100)),
        mappedRead("B", true, "1", 150, "1", 150, refBases(150)),
        mappedRead("A", false, "1", 300, "1", 100, refBases(300)),
        mappedRead("C", true, "1", 600, "1", 600, refBases(600)),
        mappedRead("D", true, "2", 100, "2", 400, refBases(100)),
        mappedRead("D", false, "2", 400, "2", 100, refBases(400)),
        unmappedRead("U", true, refBases(1).reversed()),
        unmappedRead("U", false, refBases(1).reversed()))

    @Test
    fun testCreateTasksRegions()
    {
        // duplicated, overlapping, nearby and whole-contig regions select each record that starts in them once.
        // C at 600-619 overlaps the region at 615 but doesn't start in it.
        val regions = listOf(
            ChrBaseRegion("1", 90, 120), ChrBaseRegion("1", 100, 110), ChrBaseRegion("1", 110, 160),
            ChrBaseRegion("1", 299, 300), ChrBaseRegion("1", 615, 630), ChrBaseRegion("2", 1, TestBamFiles.REF_LENGTH))
        for (bamFile in writeAllFormats())
        {
            val expected = readWithHtsjdk(tempFolder.root, bamFile).filter { startsAt(it, "1", 100, 150, 300) || it.referenceName == "2" }
            assertEquals(toSortedSamStrings(expected), toSortedSamStrings(scan(bamFile, regions, false, true) { true }), bamFile.name)
        }
    }

    @Test
    fun testCreateTasksUnmapped()
    {
        for (bamFile in writeAllFormats())
        {
            val expected = readWithHtsjdk(tempFolder.root, bamFile).filter { it.readName == "U" }
            assertEquals(toSortedSamStrings(expected), toSortedSamStrings(scan(bamFile, listOf(), true, true) { true }), bamFile.name)
        }
    }

    @Test
    fun testCreateTasksWithoutBaseQuals()
    {
        val regions = listOf(ChrBaseRegion("1", 1, TestBamFiles.REF_LENGTH), ChrBaseRegion("2", 1, TestBamFiles.REF_LENGTH))
        for (bamFile in writeAllFormats())
        {
            val expected = readWithHtsjdk(tempFolder.root, bamFile)
                .filter { it.readName != "B" }
                .onEach { it.baseQualities = SAMRecord.NULL_QUALS }
            val scanned = scan(bamFile, regions, true, false) { it.readName != "B" }
            assertEquals(toSortedSamStrings(expected), toSortedSamStrings(scanned), bamFile.name)
        }
    }

    @Test
    fun testCreateTasksUnsortedCram()
    {
        // contig 2's container comes before contig 1's, though the header says coordinate sorted
        val unsorted = listOf(
            mappedRead("D", true, "2", 100, "2", 100, refBases(100)), mappedRead("A", true, "1", 100, "1", 100, refBases(100)))
        val cramFile = writeCram(tempFolder.root, unsorted, containersOf(1))
        val regions = listOf(ChrBaseRegion("1", 1, 200), ChrBaseRegion("2", 1, 200))
        val expected = readWithHtsjdk(tempFolder.root, cramFile)
        assertEquals(toSortedSamStrings(expected), toSortedSamStrings(scan(cramFile, regions, false, true) { true }))
    }

    @Test
    fun testValidationStringency()
    {
        // the header's @SQ line has a field without a colon, which STRICT rejects and LENIENT tolerates
        val samFile = File(tempFolder.root, "bad_header.sam")
        samFile.writeText("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:1\tLN:1000\tBAD\n")
        assertFailsWith<SAMFormatException> { ParallelBamReader(samFile, null, ValidationStringency.STRICT) }
        ParallelBamReader(samFile, null, ValidationStringency.LENIENT).close()
    }

    @Test
    fun testGroupNearbyIntervals()
    {
        // gaps of 39 and 139 bases with a maximum gap of 100, then a new contig, then an interval split into 1000 base pieces.
        // The first piece doesn't join the interval before it, as the group would span more than 1000 bases.
        val intervals = listOf(
            QueryInterval(0, 1, 10), QueryInterval(0, 50, 60), QueryInterval(0, 200, 210),
            QueryInterval(1, 1, 10), QueryInterval(1, 100, 2600))
        val expected = listOf(
            listOf(listOf(0, 1, 10), listOf(0, 50, 60)),
            listOf(listOf(0, 200, 210)),
            listOf(listOf(1, 1, 10)),
            listOf(listOf(1, 100, 1099)),
            listOf(listOf(1, 1100, 2099)),
            listOf(listOf(1, 2100, 2600)))
        val groups = groupNearbyIntervals(intervals, 100, 1000)
        assertEquals(expected, groups.map { group -> group.map { listOf(it.referenceIndex, it.start, it.end) } })
    }

    @Test
    fun testGroupNearbyContainers()
    {
        // gaps of 0, 30 and 140 bytes with a maximum gap of 100. The 1090 byte container joins neither neighbour,
        // as either group would span more than 1000 bytes.
        val containers = listOf(container(0, 10), container(10, 20), container(50, 60), container(200, 210),
            container(210, 1300), container(1300, 1310))
        val expected = listOf(
            listOf(container(0, 10), container(10, 20), container(50, 60)),
            listOf(container(200, 210)),
            listOf(container(210, 1300)),
            listOf(container(1300, 1310)))
        assertEquals(expected, groupNearbyContainers(containers, 100, 1000))
    }

    @Test
    fun testDescribeTask()
    {
        // shows the first and last bases of the intervals, without the gaps between them
        val dictionary = TestBamFiles.HEADER.sequenceDictionary
        val contig1Intervals = listOf(QueryInterval(0, 100, 200), QueryInterval(0, 1500, 2000))
        assertEquals("1:100-2,000", describeTask(contig1Intervals, false, dictionary))
        assertEquals("1:100-2:50", describeTask(listOf(QueryInterval(0, 100, 200), QueryInterval(1, 10, 50)), false, dictionary))
        assertEquals("unmapped", describeTask(listOf(), true, dictionary))
        assertEquals("1:100-2,000 and unmapped", describeTask(contig1Intervals, true, dictionary))
    }

    @Test
    fun testDescribeCramSpan()
    {
        // shows the bases the containers hold, from the first entry's start to the last entry's end
        val dictionary = TestBamFiles.HEADER.sequenceDictionary
        val entries = listOf(craiEntry(0, 100, 101), craiEntry(1, 10, 41), craiEntry(SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX, 0, 0))
        assertEquals("1:100-2:50 and unmapped", describeCramSpan(entries, true, dictionary))
        assertEquals("1:100-2:50", describeCramSpan(entries, false, dictionary))
    }

    private fun writeAllFormats(): List<File>
    {
        val bamFile = writeBam(tempFolder.root, records)
        val cramFile = writeCram(tempFolder.root, records, containersOf(2))
        // default encoding puts all records in one container, holding both contigs and the unmapped reads
        val multiRefCramFile = writeCram(tempFolder.root, records, CRAMEncodingStrategy(), "multi_ref.cram")
        return listOf(bamFile, cramFile, multiRefCramFile)
    }

    private fun scan(
        bamFile: File, regions: List<ChrBaseRegion>, includeUnmapped: Boolean, includeBaseQuals: Boolean,
        filterWithoutBaseQuals: (SAMRecord) -> Boolean): List<SAMRecord>
    {
        val scanned = ArrayList<SAMRecord>()
        val request = ScanRequest(regions, includeUnmapped, includeBaseQuals) { processorOf(filterWithoutBaseQuals) { scanned.add(it) } }
        ParallelBamReader(bamFile, writeReference(tempFolder.root), ValidationStringency.STRICT).use { reader -> reader.createTasks(request).forEach { it.run() } }
        return scanned
    }

    private fun container(offset: Long, endOffset: Long) = CramContainer(offset, endOffset, listOf())

    private fun craiEntry(sequenceId: Int, alignmentStart: Int, alignmentSpan: Int) =
        CRAIEntry(sequenceId, alignmentStart, alignmentSpan, 0, 0, 0)

    private fun startsAt(record: SAMRecord, contig: String, vararg starts: Int): Boolean
    {
        return record.referenceName == contig && record.alignmentStart in starts
    }
}
