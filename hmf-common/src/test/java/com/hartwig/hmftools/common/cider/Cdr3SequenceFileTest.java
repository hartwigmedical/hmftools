package com.hartwig.hmftools.common.cider;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.List;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

public class Cdr3SequenceFileTest
{
    @Rule
    public TemporaryFolder temp = new TemporaryFolder();

    private static final String HEADER = "cdr3Seq\tcdr3AA\tlocus\tfilter\talignmentStatus\tminHighQualBaseReads\tassignedReads\t"
            + "inFrame\tcontainsStop\tvGene\tdGene\tjGene";

    @Test
    public void testRead() throws IOException
    {
        // Cider writes an empty value when a gene is not found.
        File file = writeFile(
                HEADER + "\tSHMStatus",
                "TGTGCGAGAGATCGGGGCTACTTTGACTACTGG\tCARDRGYFDYW\tIGH\tPASS\tV_D_J\t10\t20\ttrue\tfalse\tIGHV3-23*01\t\tIGHJ4*02\tMUTATED");

        Cdr3Sequence expected = new Cdr3Sequence(
                "TGTGCGAGAGATCGGGGCTACTTTGACTACTGG", "CARDRGYFDYW", "IGH", "PASS", "V_D_J", 10, 20, true, false,
                "IGHV3-23*01", null, "IGHJ4*02", "MUTATED");

        assertEquals(List.of(expected), Cdr3SequenceFile.read(file.getPath()));
    }

    @Test
    public void testReadWithoutShmStatus() throws IOException
    {
        // Cider before 1.2 has no SHMStatus column.
        File file = writeFile(
                HEADER,
                "TGTGCGAGAGATCGGGGCTACTTTGACTACTGG\tCARDRGYFDYW\tIGH\tPASS\tV_D_J\t10\t20\ttrue\tfalse\tIGHV3-23*01\t\tIGHJ4*02");

        assertNull(Cdr3SequenceFile.read(file.getPath()).get(0).shmStatus());
    }

    @Test
    public void testGenerateFilenameForReading() throws IOException
    {
        String dir = temp.newFolder().getPath();
        String zipped = dir + File.separator + "SAMPLE.cider.vdj.tsv.gz";
        String unzipped = dir + File.separator + "SAMPLE.cider.vdj.tsv";

        // Neither file exists, so the expected zipped name is returned for the error message.
        assertEquals(zipped, Cdr3SequenceFile.generateFilenameForReading(dir, "SAMPLE"));

        Files.createFile(Paths.get(unzipped));
        assertEquals(unzipped, Cdr3SequenceFile.generateFilenameForReading(dir, "SAMPLE"));

        // The zipped file is preferred when both exist.
        Files.createFile(Paths.get(zipped));
        assertEquals(zipped, Cdr3SequenceFile.generateFilenameForReading(dir, "SAMPLE"));
    }

    private File writeFile(final String... lines) throws IOException
    {
        File file = temp.newFile("sample.cider.vdj.tsv");
        Files.write(file.toPath(), List.of(lines));
        return file;
    }
}
