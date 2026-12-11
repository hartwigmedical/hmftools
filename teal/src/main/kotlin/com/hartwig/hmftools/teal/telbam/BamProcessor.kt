package com.hartwig.hmftools.teal.telbam

import com.google.common.util.concurrent.ThreadFactoryBuilder
import com.hartwig.hmftools.common.bam.SamRecordUtils
import com.hartwig.hmftools.common.bam.reader.ParallelBamReader
import com.hartwig.hmftools.common.bam.reader.ReaderRequest
import com.hartwig.hmftools.common.bam.reader.ReaderTask
import com.hartwig.hmftools.common.bam.reader.ReaderTaskProcessor
import com.hartwig.hmftools.common.region.ChrBaseRegion
import com.hartwig.hmftools.teal.ReadGroup
import com.hartwig.hmftools.teal.TealUtils
import htsjdk.samtools.SAMFileHeader
import htsjdk.samtools.SAMRecord
import htsjdk.samtools.ValidationStringency
import htsjdk.samtools.cram.build.CRAMReferenceRegion
import org.apache.logging.log4j.LogManager
import java.io.File
import java.util.concurrent.*

// Scans a BAM or CRAM for telomeric fragments. Reader threads run BAM reader tasks in parallel and pass candidate reads
// to the shared record writer.
class BamProcessor(val config: TelbamParams)
{
    private val logger = LogManager.getLogger(javaClass)

    fun processBam()
    {
        logger.info("processing bam: {}", config.bamFile)

        val refGenomeFile = config.refGenomeFile?.takeIf { it.isNotEmpty() }?.let(::File)
        ParallelBamReader(File(config.bamFile!!), refGenomeFile, ValidationStringency.SILENT) { source, header ->
            CRAMReferenceRegion(source, header.sequenceDictionary)
        }.use { bamReader ->
            val writer = BamRecordWriter(config, bamReader.header())
            val executorService = createExecutorService()
            try
            {
                scanBam(bamReader, writer, executorService)
            }
            finally
            {
                executorService.shutdownNow()
                executorService.awaitTermination(Long.MAX_VALUE, TimeUnit.NANOSECONDS)
            }
            writer.finish()
        }
    }

    private fun createExecutorService(): ExecutorService
    {
        // we create one less for the bam writer
        val numBamReaders = Math.max(config.threadCount - 1, 1)
        val numDigits = numBamReaders.toString().length
        val namedThreadFactory = ThreadFactoryBuilder().setNameFormat("thread-%0${numDigits}d").build()
        return Executors.newFixedThreadPool(numBamReaders, namedThreadFactory)
    }

    private fun scanBam(bamReader: ParallelBamReader, writer: BamRecordWriter, executorService: ExecutorService)
    {
        val contigRegions = contigRegions(bamReader.header())
        runTasksTillCompletion(executorService, bamReader.createTasks(ReaderRequest(contigRegions, true, true) { SeedProcessor(writer) }))
        logger.info("initial BAM file processing complete")

        // we want to process until no new reads have been accepted
        while (writer.incompleteReadGroups.isNotEmpty())
        {
            val numAcceptedReads = writer.numAcceptedReads

            val readGroups = writer.incompleteReadGroups.values
            val missingReadRegions = missingReadRegions(readGroups)
            val includeUnmapped = readGroups.any { it.isMissingUnmappedMate() }
            val incompleteReadNames = writer.incompleteReadGroups.keys.toHashSet()

            logger.info("processing {} missing read regions", missingReadRegions.size)

            val request = ReaderRequest(missingReadRegions, includeUnmapped, true) { MissingReadProcessor(incompleteReadNames, writer) }
            runTasksTillCompletion(executorService, bamReader.createTasks(request))
            if (writer.numAcceptedReads == numAcceptedReads)
            {
                // no change, so we did not find any more reads
                break
            }
        }
    }

    // run the bam reader and record writer threads till completion
    @Throws(InterruptedException::class)
    private fun runTasksTillCompletion(executorService: ExecutorService, tasks: List<ReaderTask>)
    {
        val bamReaderTasks = tasks.map { executorService.submit(it) }
        // wait for reader tasks to finish
        for (t in bamReaderTasks)
        {
            t.get()
        }
        logger.info("{} bam reader tasks finished", bamReaderTasks.size)
    }

    private fun contigRegions(header: SAMFileHeader): List<ChrBaseRegion>
    {
        val sequences = header.sequenceDictionary.sequences
        return sequences.filter { isIncludedChromosome(it.sequenceName) }.map { ChrBaseRegion(it.sequenceName, 1, it.sequenceLength) }
    }

    private fun missingReadRegions(readGroups: Collection<ReadGroup>): List<ChrBaseRegion>
    {
        return readGroups.flatMap { readGroup ->
            assert(readGroup.invariant())
            readGroup.findMissingReadBaseRegions()
        }.filter { isIncludedChromosome(it.Chromosome) }
    }

    private fun isIncludedChromosome(chromosome: String): Boolean
    {
        return config.specificChromosomes.isEmpty() || config.specificChromosomes.contains(chromosome)
    }
}

// Passes telomeric reads, and later reads in the same task with a telomeric read's name. Reads of a fragment that come
// earlier, or in other tasks, are found by the missing read passes.
private class SeedProcessor(private val writer: BamRecordWriter) : ReaderTaskProcessor
{
    private val seedNames = HashSet<String>()
    private val passedIsSeed = ArrayDeque<Boolean>()

    override fun filterWithoutBaseQuals(record: SAMRecord): Boolean
    {
        if (record.hasAttribute(SamRecordUtils.CONSENSUS_READ_ATTRIBUTE))
        {
            return false
        }
        val isSeed = TealUtils.hasTelomericContent(record.readString)
        if (isSeed)
        {
            seedNames.add(record.readName)
        }
        else if (record.readName !in seedNames)
        {
            return false
        }
        passedIsSeed.addLast(isSeed)
        return true
    }

    override fun consume(record: SAMRecord)
    {
        writer.processReadRecord(record, passedIsSeed.removeFirst())
    }
}

// Passes the reads of groups that were incomplete when the pass started.
private class MissingReadProcessor(private val incompleteReadNames: Set<String>, private val writer: BamRecordWriter) : ReaderTaskProcessor
{
    override fun filterWithoutBaseQuals(record: SAMRecord): Boolean
    {
        return record.readName in incompleteReadNames && !record.hasAttribute(SamRecordUtils.CONSENSUS_READ_ATTRIBUTE)
    }

    override fun consume(record: SAMRecord)
    {
        writer.processMissingReadRecord(record)
    }
}
