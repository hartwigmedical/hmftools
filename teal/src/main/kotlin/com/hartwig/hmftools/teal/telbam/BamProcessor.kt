package com.hartwig.hmftools.teal.telbam

import com.google.common.util.concurrent.ThreadFactoryBuilder
import com.hartwig.hmftools.common.bam.SamRecordUtils
import com.hartwig.hmftools.common.region.ChrBaseRegion
import com.hartwig.hmftools.teal.ReadGroup
import com.hartwig.hmftools.teal.TealUtils
import com.hartwig.hmftools.teal.bam.ParallelBamReader
import com.hartwig.hmftools.teal.bam.ScanRequest
import com.hartwig.hmftools.teal.bam.ScanTask
import htsjdk.samtools.SAMFileHeader
import htsjdk.samtools.SAMRecord
import htsjdk.samtools.ValidationStringency
import org.apache.logging.log4j.LogManager
import java.io.File
import java.util.*
import java.util.concurrent.*

// use a blocking queue architecture to process a bam file
// it creates multiple bam reader worker threads to read the bam file, and a writer thread to
// drain the output
class BamProcessor(val config: TelbamParams)
{
    private val logger = LogManager.getLogger(javaClass)

    private val incompleteReadNames: MutableSet<String> = Collections.newSetFromMap(ConcurrentHashMap())

    fun processBam()
    {
        logger.info("processing bam: {}", config.bamFile)

        val refGenomeFile = config.refGenomeFile?.takeIf { it.isNotEmpty() }?.let(::File)
        ParallelBamReader(File(config.bamFile!!), refGenomeFile, ValidationStringency.LENIENT).use { bamReader ->
            val writer = BamRecordWriter(config, bamReader.header, incompleteReadNames)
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
        val contigRegions = contigRegions(bamReader.header)
        runTasksTillCompletion(executorService, bamReader.createTasks(createScanRequest(contigRegions, true, writer)))
        logger.info("initial BAM file processing complete")

        writer.setProcessingMissingReadRegions(true)

        // we want to process until no new reads have been accepted
        while (writer.incompleteReadGroups.isNotEmpty())
        {
            val numAcceptedReads = writer.numAcceptedReads

            val readGroups = writer.incompleteReadGroups.values
            val missingReadRegions = missingReadRegions(readGroups)
            val includeUnmapped = readGroups.any { it.isMissingUnmappedMate() }

            logger.info("processing {} missing read regions", missingReadRegions.size)

            runTasksTillCompletion(executorService, bamReader.createTasks(createScanRequest(missingReadRegions, includeUnmapped, writer)))
            if (writer.numAcceptedReads == numAcceptedReads)
            {
                // no change, so we did not find any more reads
                break
            }
        }
    }

    private fun createScanRequest(regions: List<ChrBaseRegion>, includeUnmapped: Boolean, writer: BamRecordWriter): ScanRequest
    {
        return ScanRequest(regions, includeUnmapped, includeBaseQuals = true, ::isCandidateRead) { read -> processRead(read, writer) }
    }

    private fun isCandidateRead(read: SAMRecord): Boolean
    {
        if (read.hasAttribute(SamRecordUtils.CONSENSUS_READ_ATTRIBUTE))
        {
            return false
        }
        return TealUtils.hasTelomericContent(read.readString) || incompleteReadNames.contains(read.readName)
    }

    private fun processRead(read: SAMRecord, writer: BamRecordWriter)
    {
        writer.processReadRecord(read, TealUtils.hasTelomericContent(read.readString))
    }

    // run the bam reader and record writer threads till completion
    @Throws(InterruptedException::class)
    private fun runTasksTillCompletion(executorService: ExecutorService, tasks: List<ScanTask>)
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
