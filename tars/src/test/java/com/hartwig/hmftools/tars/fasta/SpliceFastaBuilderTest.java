package com.hartwig.hmftools.tars.fasta;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.tars.fasta.SpliceFastaBuilder.packChromosomeContig;

import static org.junit.Assert.assertEquals;

import java.util.ArrayList;
import java.util.List;

import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.tars.common.ContigEntry;
import com.hartwig.hmftools.tars.fasta.TranscriptContigBuilder.TranscriptContigResult;

import org.junit.Test;

public class SpliceFastaBuilderTest
{
    private static final int SPACER = 5;

    @Test
    public void testTwoTranscriptsAreSeparatedBySpacer()
    {
        List<BaseRegion> firstExons = List.of(new BaseRegion(100, 103));
        List<BaseRegion> secondExons = List.of(new BaseRegion(200, 202));

        List<ContigEntry> entries = new ArrayList<>();
        String sequence = packChromosomeContig(
                "1_tx", List.of(
                        new TranscriptContigResult("G_T1", "GENE_T1", "T1", CHR_1, 1, firstExons, "AAAA"),
                        new TranscriptContigResult("G_T2", "GENE_T2", "T2", CHR_1, 1, secondExons, "CCC")), entries, SPACER);

        assertEquals("AAAA" + "NNNNN" + "CCC", sequence);
        assertEquals(
                List.of(
                        new ContigEntry(new ChrBaseRegion("1_tx", 1, 4), "G_T1", "GENE_T1", "T1", CHR_1, 1, firstExons),
                        new ContigEntry(new ChrBaseRegion("1_tx", 10, 12), "G_T2", "GENE_T2", "T2", CHR_1, 1, secondExons)), entries);
    }
}
