package com.hartwig.hmftools.tars.common;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_2;
import static com.hartwig.hmftools.common.utils.file.FileDelimiters.TSV_DELIM;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Collectors;

import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;

import org.junit.Test;

public class ContigSidecarTest
{
    @Test
    public void testRoundTrip() throws IOException
    {
        File tempFile = Files.createTempFile("contig_sidecar_", ".tsv").toFile();
        tempFile.deleteOnExit();

        List<ContigEntry> entries = List.of(
                new ContigEntry(
                        new ChrBaseRegion("chr1_tx", 1, 200), "ENSG0000001", "GENEA", "ENST0000001", CHR_1, 1,
                        List.of(new BaseRegion(100, 199), new BaseRegion(300, 399))),
                new ContigEntry(
                        new ChrBaseRegion("chr2_tx", 1, 51), "ENSG0000002", "GENEB", "ENST0000002", CHR_2, -1,
                        List.of(new BaseRegion(1000, 1050))),
                ContigEntry.annotationOnly("ENSG0000004", "GENED", "ENST0000004", CHR_2, -1, List.of(new BaseRegion(500, 549))));

        ContigSidecar.write(tempFile.getAbsolutePath(), entries);
        assertEquals(entries, ContigSidecar.read(tempFile.getAbsolutePath()));

        ContigSidecar.write(tempFile.getAbsolutePath(), List.of());
        assertTrue(ContigSidecar.read(tempFile.getAbsolutePath()).isEmpty());
    }

    @Test
    public void testAnnotationOnlyRowsReadWithoutContigRegion() throws IOException
    {
        File tempFile = Files.createTempFile("contig_sidecar_annotation_", ".tsv").toFile();
        tempFile.deleteOnExit();

        String header = Arrays.stream(ContigSidecar.Column.values())
                .map(Enum::name)
                .collect(Collectors.joining(TSV_DELIM));
        String namedRow = String.join(
                TSV_DELIM, "annotation", "0", "0", "ENSG0000003", "GENEC", "ENST0000003", CHR_1, "1", "100-199;300-399");
        Files.writeString(tempFile.toPath(), header + "\n" + namedRow + "\n");

        ContigEntry expected = ContigEntry.annotationOnly(
                "ENSG0000003", "GENEC", "ENST0000003", CHR_1, 1, List.of(new BaseRegion(100, 199), new BaseRegion(300, 399)));
        assertEquals(List.of(expected), ContigSidecar.read(tempFile.getAbsolutePath()));
    }
}
