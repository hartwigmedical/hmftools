package com.hartwig.hmftools.teal.telbam

import com.hartwig.hmftools.common.bam.CramContainerSpan
import com.hartwig.hmftools.common.region.ChrBaseRegion
import htsjdk.samtools.SAMFileHeader
import htsjdk.samtools.SAMRecord
import htsjdk.samtools.SAMRecordIterator
import htsjdk.samtools.SamReader
import org.apache.commons.lang3.Validate

// abstraction of a bam partition
interface BamPartition
{
    override fun toString(): String
    fun forEachRecord(readers: ThreadReaders, filter: (SAMRecord) -> Boolean, action: (SAMRecord) -> Unit)

    // partition by genomic region. It only return reads where the alignment start is
    // inside the region
    class BamPartitionByRegion(private val mBaseRegion: ChrBaseRegion) : BamPartition
    {
        override fun toString(): String
        {
            return String.format("%s:%,d-%,d", mBaseRegion.chromosome(), mBaseRegion.start(), mBaseRegion.end())
        }

        override fun forEachRecord(readers: ThreadReaders, filter: (SAMRecord) -> Boolean, action: (SAMRecord) -> Unit)
        {
            iterator(readers.samReader).use { itr -> itr.forEach { record -> if (filter(record)) action(record) } }
        }

        private fun iterator(samReader: SamReader): SAMRecordIterator
        {
            val overlappingItr = samReader.query(mBaseRegion.chromosome(), mBaseRegion.start(), mBaseRegion.end(), false)

            // wrap the iterator to skip over records where the start alignment is not inside the region
            // this is to avoid processing a bam record twice if it overlaps two regions
            return object : SAMRecordIterator
            {
                var nextRead: SAMRecord? = null
                override fun assertSorted(sortOrder: SAMFileHeader.SortOrder): SAMRecordIterator
                {
                    return overlappingItr.assertSorted(sortOrder)
                }

                override fun close()
                {
                    overlappingItr.close()
                }

                override fun remove()
                {
                    throw UnsupportedOperationException("remove")
                }

                override fun hasNext(): Boolean
                {
                    if (nextRead != null) return true
                    while (overlappingItr.hasNext())
                    {
                        val r = overlappingItr.next()
                        if (mBaseRegion.containsPosition(r.alignmentStart))
                        {
                            nextRead = r
                            break
                        }
                    }
                    return nextRead != null
                }

                override fun next(): SAMRecord
                {
                    return if (nextRead != null || hasNext())
                    {
                        val r = nextRead
                        nextRead = null
                        assert(r != null)
                        Validate.isTrue(mBaseRegion.containsPosition(r!!.alignmentStart))
                        r
                    } else throw NoSuchElementException()
                }
            }
        }
    }

    // all unmapped reads
    class BamPartitionUnmapped : BamPartition
    {
        override fun toString(): String
        {
            return "unmapped"
        }

        override fun forEachRecord(readers: ThreadReaders, filter: (SAMRecord) -> Boolean, action: (SAMRecord) -> Unit)
        {
            readers.samReader.queryUnmapped().use { itr -> itr.forEach { if (filter(it)) action(it) } }
        }
    }

    class BamPartitionByCramContainers(private val span: CramContainerSpan, private val refContigIndices: Set<Int>) : BamPartition
    {
        override fun toString(): String
        {
            return span.toString()
        }

        override fun forEachRecord(readers: ThreadReaders, filter: (SAMRecord) -> Boolean, action: (SAMRecord) -> Unit)
        {
            readers.cramReader.readFiltered(span, { record -> record.referenceIndex in refContigIndices && filter(record) }, { action(it) })
        }
    }

    companion object
    {
        // a bam partition of reads that start in region
        fun ofRegion(baseRegion: ChrBaseRegion): BamPartition
        {
            return BamPartitionByRegion(baseRegion)
        }

        fun ofUnmapped(): BamPartition
        {
            return BamPartitionUnmapped()
        }

        fun ofCramContainers(span: CramContainerSpan, refContigIndices: Set<Int>): BamPartition
        {
            return BamPartitionByCramContainers(span, refContigIndices)
        }
    }
}