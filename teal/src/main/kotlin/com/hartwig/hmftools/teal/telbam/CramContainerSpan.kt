package com.hartwig.hmftools.teal.telbam

import htsjdk.samtools.CRAMCRAIIndexer
import htsjdk.samtools.SamFiles
import htsjdk.samtools.cram.CRAIEntry
import htsjdk.samtools.util.FileExtensions
import java.io.File
import java.io.FileInputStream

data class CramContainerSpan(
    val containerOffsets: List<Long>
)
{
    init
    {
        require(containerOffsets.isNotEmpty()) { "container span is empty" }
    }

    override fun toString(): String
    {
        return String.format("containers(%,d-%,d)", containerOffsets.first(), containerOffsets.last())
    }

    companion object
    {
        // Splits a CRAM file into a list of spans, using the CRAI file. Includes only regions which pass the filter.
        fun split(cramFile: File, entryFilter: (CRAIEntry) -> Boolean, containersPerSpan: Int): List<CramContainerSpan>
        {
            val indexFile = SamFiles.findIndex(cramFile)
            require(indexFile != null && indexFile.name.endsWith(FileExtensions.CRAM_INDEX)) { "CRAM index must be a CRAI: $cramFile" }

            val containerOffsets = FileInputStream(indexFile).use { CRAMCRAIIndexer.readIndex(it).craiEntries }
                .filter(entryFilter)
                .map { it.containerStartByteOffset }
                .distinct()
                .sorted()
            return containerOffsets.chunked(containersPerSpan).map { CramContainerSpan(it) }
        }
    }
}
