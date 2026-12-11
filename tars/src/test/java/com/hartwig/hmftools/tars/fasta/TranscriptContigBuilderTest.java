package com.hartwig.hmftools.tars.fasta;

import static com.hartwig.hmftools.common.genome.region.Strand.NEG_STRAND;
import static com.hartwig.hmftools.common.genome.region.Strand.POS_STRAND;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.GeneTestUtils.createEnsemblGeneData;

import static org.junit.Assert.assertEquals;

import java.util.List;

import com.hartwig.hmftools.common.gene.ExonData;
import com.hartwig.hmftools.common.gene.GeneData;
import com.hartwig.hmftools.common.gene.TranscriptData;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.test.MockRefGenome;
import com.hartwig.hmftools.tars.fasta.TranscriptContigBuilder.TranscriptContigResult;

import org.junit.Test;

public class TranscriptContigBuilderTest
{
    private static final String GENE_ID = "ENSG00000171862";
    private static final String GENE_NAME = "PTEN";
    private static final String TRANS_NAME = "ENST00000399770";

    @Test
    public void testExonsJoinedInGenomicOrder()
    {
        MockRefGenome refGenome = buildMockRef();
        TranscriptContigBuilder builder = new TranscriptContigBuilder(refGenome);
        List<BaseRegion> exonSpans = List.of(new BaseRegion(100, 199), new BaseRegion(300, 399), new BaseRegion(500, 549));
        String exonSequence = refGenome.getBaseString(CHR_1, 100, 199)
                + refGenome.getBaseString(CHR_1, 300, 399)
                + refGenome.getBaseString(CHR_1, 500, 549);

        TranscriptData forwardTranscript = transcript();
        addExon(forwardTranscript, 100, 199, 1);
        addExon(forwardTranscript, 300, 399, 2);
        addExon(forwardTranscript, 500, 549, 3);
        assertEquals(
                new TranscriptContigResult(GENE_ID, GENE_NAME, TRANS_NAME, CHR_1, POS_STRAND, exonSpans, exonSequence),
                builder.build(gene(POS_STRAND), forwardTranscript));

        // Rank-order for a negative-strand transcript is genomic-descending; builder must re-sort to genomic-ascending.
        TranscriptData reverseTranscript = transcript();
        addExon(reverseTranscript, 500, 549, 1);
        addExon(reverseTranscript, 300, 399, 2);
        addExon(reverseTranscript, 100, 199, 3);
        assertEquals(
                new TranscriptContigResult(GENE_ID, GENE_NAME, TRANS_NAME, CHR_1, NEG_STRAND, exonSpans, exonSequence),
                builder.build(gene(NEG_STRAND), reverseTranscript));
    }

    private static GeneData gene(final byte strand)
    {
        return createEnsemblGeneData(GENE_ID, GENE_NAME, CHR_1, strand, 100, 549);
    }

    // GeneTestUtils.createTransExons only models uniform exon length and genomic-ascending rank; these tests need
    // non-uniform exons (100/100/50bp) and a negative-strand transcript whose ranks descend genomically
    private static TranscriptData transcript()
    {
        return new TranscriptData(1, TRANS_NAME, GENE_ID, true, POS_STRAND, 0, 0, null, null, "protein_coding", null);
    }

    private static void addExon(final TranscriptData transcript, final int start, final int end, final int rank)
    {
        transcript.exons().add(new ExonData(transcript.TransId, start, end, rank, -1, -1));
    }

    private static MockRefGenome buildMockRef()
    {
        // position-varying bases so sequence-content assertions catch bad concatenations
        MockRefGenome refGenome = new MockRefGenome(true);
        char[] alphabet = { 'A', 'C', 'G', 'T' };
        StringBuilder bases = new StringBuilder();
        bases.append('N'); // pad index 0
        for(int i = 1; i <= 1000; ++i)
        {
            bases.append(alphabet[i % 4]);
        }
        refGenome.RefGenomeMap.put(CHR_1, bases.toString());
        return refGenome;
    }
}
