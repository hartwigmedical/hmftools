package com.hartwig.hmftools.teal.bam

import com.hartwig.hmftools.common.region.ChrBaseRegion
import com.hartwig.hmftools.teal.bam.TestBamFiles.REF_LENGTH
import com.hartwig.hmftools.teal.bam.TestBamFiles.TELOMERIC_BASES
import com.hartwig.hmftools.teal.bam.TestBamFiles.baseQualsSharingBlock
import com.hartwig.hmftools.teal.bam.TestBamFiles.containersOf
import com.hartwig.hmftools.teal.bam.TestBamFiles.mappedRead
import com.hartwig.hmftools.teal.bam.TestBamFiles.readWithHtsjdk
import com.hartwig.hmftools.teal.bam.TestBamFiles.refBases
import com.hartwig.hmftools.teal.bam.TestBamFiles.toSamStrings
import com.hartwig.hmftools.teal.bam.TestBamFiles.unmappedRead
import com.hartwig.hmftools.teal.bam.TestBamFiles.writeBam
import com.hartwig.hmftools.teal.bam.TestBamFiles.writeCram
import com.hartwig.hmftools.teal.bam.TestBamFiles.writeReference
import htsjdk.samtools.SAMRecord
import htsjdk.samtools.ValidationStringency
import htsjdk.samtools.cram.structure.DataSeries
import org.junit.Rule
import org.junit.rules.TemporaryFolder
import java.io.File
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

class ScanTaskTest
{
    @get:Rule
    val tempFolder = TemporaryFolder()

    // two records per container: A pair, B pair, unmapped U pair
    private val fragments = listOf(
        mappedRead("A", true, "1", 100, "1", 300, TELOMERIC_BASES),
        mappedRead("A", false, "1", 300, "1", 100, refBases(300)),
        mappedRead("B", true, "1", 500, "1", 700, refBases(500)),
        mappedRead("B", false, "1", 700, "1", 500, refBases(700)),
        unmappedRead("U", true, refBases(1).reversed()),
        unmappedRead("U", false, refBases(1).reversed()))

    private val wholeContig1 = listOf(ChrBaseRegion("1", 1, REF_LENGTH))

    @Test
    fun testReadCram()
    {
        // the filter sees each record once without base quals, and passes A's telomeric read then its mate.
        // Only A's container is decoded again with base quals for the consumer.
        val cramFile = writeCram(tempFolder.root, fragments, containersOf(2))
        val (counts, processor) = read(cramFile, wholeContig1, true, ::telomericFragmentFilter).single()

        assertEquals(listOf("A", "A", "B", "B", "U", "U"), processor.filtered.map { it.readName })
        assertTrue(processor.filtered.all { it.baseQualities.isEmpty() })
        assertEquals(toSamStrings(readFragmentWithHtsjdk(cramFile, "A")), toSamStrings(processor.consumed))
        assertEquals(RecordCounts(6, 6, 2), counts)
    }

    @Test
    fun testReadCramSharedBlock()
    {
        // base quals can't be skipped, so every container is decoded once with them
        val cramFile = writeCram(tempFolder.root, fragments, baseQualsSharingBlock(DataSeries.RN_ReadName))
        val (counts, processor) = read(cramFile, wholeContig1, true, ::telomericFragmentFilter).single()

        assertEquals(listOf("A", "A", "B", "B", "U", "U"), processor.filtered.map { it.readName })
        assertEquals(toSamStrings(readFragmentWithHtsjdk(cramFile, "A")), toSamStrings(processor.consumed))
        assertEquals(RecordCounts(6, 6, 2), counts)
    }

    @Test
    fun testReadCramAll()
    {
        // the consumer gets the passed records in the order the filter passed them
        val cramFile = writeCram(tempFolder.root, fragments, containersOf(2))
        val (counts, processor) = read(cramFile, wholeContig1, true) { { true } }.single()

        assertEquals(processor.filtered.map(::recordKey), processor.consumed.map(::recordKey))
        assertEquals(toSamStrings(readWithHtsjdk(tempFolder.root, cramFile)), toSamStrings(processor.consumed))
        assertEquals(RecordCounts(6, 6, 6), counts)
    }

    @Test
    fun testReadCramWithoutBaseQualsSharedBlock()
    {
        val cramFile = writeCram(tempFolder.root, fragments, baseQualsSharingBlock(DataSeries.RN_ReadName))
        val expected = readWithHtsjdk(tempFolder.root, cramFile).onEach { it.baseQualities = SAMRecord.NULL_QUALS }
        val (_, processor) = read(cramFile, wholeContig1, false) { { true } }.single()

        assertEquals(toSamStrings(expected), toSamStrings(processor.consumed))
    }

    @Test
    fun testReadCounts()
    {
        // The region 1:110-650 holds B, A's mate and C, and the filter rejects B. A at 100-119 overlaps the region,
        // so the BAM query decodes it, but it doesn't start in the region. The BAM unmapped task reads U's pair.
        // The CRAM reads one span of containers [A, B], [A's mate, C] and [U, U], skipping D's container.
        val records = listOf(
            mappedRead("A", true, "1", 100, "1", 300, refBases(100)),
            mappedRead("B", true, "1", 150, "1", 150, refBases(150)),
            mappedRead("A", false, "1", 300, "1", 100, refBases(300)),
            mappedRead("C", true, "1", 600, "1", 600, refBases(600)),
            mappedRead("D", true, "2", 100, "2", 400, refBases(100)),
            mappedRead("D", false, "2", 400, "2", 100, refBases(400)),
            unmappedRead("U", true, refBases(1).reversed()),
            unmappedRead("U", false, refBases(1).reversed()))
        val bamFile = writeBam(tempFolder.root, records)
        val cramFile = writeCram(tempFolder.root, records, containersOf(2))
        val regions = listOf(ChrBaseRegion("1", 110, 650))
        val createFilter = { { record: SAMRecord -> record.readName != "B" } }
        for (includeBaseQuals in listOf(true, false))
        {
            assertEquals(
                listOf(RecordCounts(2, 2, 2), RecordCounts(4, 3, 2)),
                read(bamFile, regions, includeBaseQuals, createFilter).map { it.first })
            assertEquals(listOf(RecordCounts(6, 5, 4)), read(cramFile, regions, includeBaseQuals, createFilter).map { it.first })
        }
    }

    // records the records the reader passes to one task's processor
    private class RecordingProcessor(private val filter: (SAMRecord) -> Boolean) : RecordProcessor
    {
        val filtered = ArrayList<SAMRecord>()
        val consumed = ArrayList<SAMRecord>()

        override fun filterWithoutBaseQuals(record: SAMRecord): Boolean
        {
            filtered.add(record)
            return filter(record)
        }

        override fun consume(record: SAMRecord)
        {
            consumed.add(record)
        }
    }

    // filters as Teal does: a telomeric read passes, then later records with its name pass
    private fun telomericFragmentFilter(): (SAMRecord) -> Boolean
    {
        val seedNames = HashSet<String>()
        return { record ->
            if (record.readString.contains("TTAGGGTTAGGG"))
            {
                seedNames.add(record.readName)
                true
            }
            else
            {
                record.readName in seedNames
            }
        }
    }

    private fun recordKey(record: SAMRecord): String = "${record.readName} ${record.flags}"

    private fun readFragmentWithHtsjdk(cramFile: File, readName: String): List<SAMRecord>
    {
        return readWithHtsjdk(tempFolder.root, cramFile).filter { it.readName == readName }
    }

    // reads each task with a new processor, with unmapped records included, and returns each task's counts and processor
    private fun read(
        bamFile: File, regions: List<ChrBaseRegion>, includeBaseQuals: Boolean,
        createFilter: () -> (SAMRecord) -> Boolean): List<Pair<RecordCounts, RecordingProcessor>>
    {
        val createProcessor = { RecordingProcessor(createFilter()) }
        val request = ScanRequest(regions, true, includeBaseQuals, createProcessor)
        return ParallelBamReader(bamFile, writeReference(tempFolder.root), ValidationStringency.STRICT).use { reader ->
            reader.createTasks(request).map { task ->
                val counts = RecordCounts()
                val processor = createProcessor()
                task.read(processor, counts)
                Pair(counts, processor)
            }
        }
    }
}
