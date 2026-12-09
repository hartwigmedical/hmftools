package com.hartwig.hmftools.teal.telbam

import com.hartwig.hmftools.common.bam.SamRecordUtils
import com.hartwig.hmftools.teal.TealUtils
import htsjdk.samtools.SAMRecord
import org.apache.logging.log4j.LogManager

class PartitionReader(private val bamPartition: BamPartition,
                      private val writer: BamRecordWriter,
                      private val incompleteReadNames: MutableSet<String>)
{
    fun readPartition(readers: ThreadReaders)
    {
        var numReads = 0L
        bamPartition.forEachRecord(readers, ::isCandidateRead) { read ->
            writer.processReadRecord(read, TealUtils.hasTelomericContent(read.readString))
            ++numReads
        }
        logger.info("processed partition({}) num reads({})", bamPartition, numReads)
    }

    private fun isCandidateRead(read: SAMRecord): Boolean
    {
        if (read.hasAttribute(SamRecordUtils.CONSENSUS_READ_ATTRIBUTE))
        {
            // we want to ignore consensus read in TEAL
            return false
        }
        return TealUtils.hasTelomericContent(read.readString) || incompleteReadNames.contains(read.readName)
    }

    companion object
    {
        private val logger = LogManager.getLogger(javaClass)
    }
}