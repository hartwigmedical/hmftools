package com.hartwig.hmftools.tars.fasta;

import static com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer.referenceBases;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;

import com.hartwig.hmftools.common.gene.ExonData;
import com.hartwig.hmftools.common.gene.GeneData;
import com.hartwig.hmftools.common.gene.TranscriptData;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeInterface;
import com.hartwig.hmftools.common.region.BaseRegion;

// Joins a transcript's exon sequences from the genome, introns removed, see README What TARS does.
public class TranscriptContigBuilder
{
    private final RefGenomeInterface mRefGenome;

    public TranscriptContigBuilder(final RefGenomeInterface refGenome)
    {
        mRefGenome = refGenome;
    }

    public TranscriptContigResult build(final GeneData gene, final TranscriptData transcript)
    {
        List<BaseRegion> spans = sortedExonSpans(transcript);

        StringBuilder sequence = new StringBuilder();
        for(BaseRegion span : spans)
        {
            sequence.append(new String(
                    referenceBases(mRefGenome, gene.Chromosome, span.start(), span.end())));
        }

        return new TranscriptContigResult(
                gene.GeneId, gene.GeneName, transcript.TransName, gene.Chromosome, gene.Strand,
                spans, sequence.toString());
    }

    // ensembl stores exons by rank; sort by genomic start
    static List<BaseRegion> sortedExonSpans(final TranscriptData transcript)
    {
        List<ExonData> ordered = new ArrayList<>(transcript.exons());
        ordered.sort(Comparator.comparingInt(exon -> exon.Start));

        List<BaseRegion> spans = new ArrayList<>(ordered.size());
        for(ExonData exon : ordered)
        {
            spans.add(new BaseRegion(exon.Start, exon.End));
        }
        return spans;
    }

    public record TranscriptContigResult(
            String geneId,
            String geneName,
            String transName,
            String chromosome,
            int strand,
            List<BaseRegion> exonSpans,
            String sequence)
    {
        public TranscriptContigResult
        {
            exonSpans = List.copyOf(exonSpans);
        }
    }
}
