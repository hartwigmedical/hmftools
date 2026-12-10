package com.hartwig.hmftools.teal.bam

import htsjdk.samtools.SAMSequenceRecord
import htsjdk.samtools.reference.FastaSequenceIndexCreator
import org.junit.Rule
import org.junit.rules.TemporaryFolder
import java.io.File
import kotlin.test.Test
import kotlin.test.assertEquals

class CramRefGenomeSourceTest
{
    @get:Rule
    val tempFolder = TemporaryFolder()

    @Test
    fun testGetReferenceBasesByRegion()
    {
        // bases come back upper case, and a region running past the contig end stops at the end
        val refGenomeFile = File(tempFolder.root, "ref.fasta")
        refGenomeFile.writeText(">1\nacgtACGTnN\n>2\nTTTT\n")
        FastaSequenceIndexCreator.create(refGenomeFile.toPath(), true)
        val contig = SAMSequenceRecord("1", 10)

        CramRefGenomeSource(refGenomeFile).use { source ->
            assertEquals("ACGTACGTNN", String(source.getReferenceBases(contig, true)))
            assertEquals("GTAC", String(source.getReferenceBasesByRegion(contig, 2, 4)))
            assertEquals("NN", String(source.getReferenceBasesByRegion(contig, 8, 5)))
        }
    }
}
