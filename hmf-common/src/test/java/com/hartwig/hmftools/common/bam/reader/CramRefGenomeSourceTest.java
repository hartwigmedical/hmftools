package com.hartwig.hmftools.common.bam.reader;

import static org.junit.Assert.assertEquals;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.reference.FastaSequenceIndexCreator;

public class CramRefGenomeSourceTest
{
    @Rule
    public TemporaryFolder mTempFolder = new TemporaryFolder();

    @Test
    public void testGetReferenceBasesByRegion() throws IOException
    {
        // bases come back upper case, and a region running past the contig end stops at the end
        File refGenomeFile = new File(mTempFolder.getRoot(), "ref.fasta");
        Files.writeString(refGenomeFile.toPath(), ">1\nacgtACGTnN\n>2\nTTTT\n");
        FastaSequenceIndexCreator.create(refGenomeFile.toPath(), true);
        SAMSequenceRecord contig = new SAMSequenceRecord("1", 10);

        try(CramRefGenomeSource source = new CramRefGenomeSource(refGenomeFile))
        {
            assertEquals("ACGTACGTNN", new String(source.getReferenceBases(contig, true)));
            assertEquals("GTAC", new String(source.getReferenceBasesByRegion(contig, 2, 4)));
            assertEquals("NN", new String(source.getReferenceBasesByRegion(contig, 8, 5)));
        }
    }
}
