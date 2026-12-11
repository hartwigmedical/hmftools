package com.hartwig.hmftools.tars.common;

import static com.hartwig.hmftools.common.utils.file.FileDelimiters.ITEM_DELIM;
import static com.hartwig.hmftools.tars.common.TarsConstants.TARS_LOGGER;

import java.util.ArrayList;
import java.util.List;
import java.util.stream.Collectors;

import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.common.utils.file.DelimFileReader;
import com.hartwig.hmftools.common.utils.file.DelimFileWriter;

// Contig mapping TSV that goes with the transcript FASTA.
//   - Written by SpliceFastaBuilder, read by TarsApplication.
//   - One row per Ensembl transcript: its span on the chromosome's _tx contig and its exons as genomic start-end pairs, e.g.
//     ContigName  ContigStart  ContigEnd  GeneId    GeneName  TransName  Chromosome  Strand  ExonSpans
//     chr1_tx     1            1657       ENSG0001  GENEA     ENST0001   chr1        1       11869-12227;12613-12721;13221-14409
public final class ContigSidecar
{
    enum Column
    {
        ContigName,
        ContigStart,
        ContigEnd,
        GeneId,
        GeneName,
        TransName,
        Chromosome,
        Strand,
        ExonSpans
    }

    private static final String SPAN_DELIM = "-";

    public static void write(final String filename, final List<ContigEntry> entries)
    {
        try(DelimFileWriter<ContigEntry> writer = new DelimFileWriter<>(
                filename, Column.values(), (entry, row) ->
        {
            ChrBaseRegion contigRegion = entry.contigRegion();
            row.set(Column.ContigName, contigRegion != null ? contigRegion.Chromosome : "");
            row.set(Column.ContigStart, contigRegion != null ? contigRegion.start() : 0);
            row.set(Column.ContigEnd, contigRegion != null ? contigRegion.end() : 0);
            row.set(Column.GeneId, entry.geneId());
            row.set(Column.GeneName, entry.geneName());
            row.set(Column.TransName, entry.transName());
            row.set(Column.Chromosome, entry.chromosome());
            row.set(Column.Strand, String.valueOf(entry.strand()));
            row.set(Column.ExonSpans, entry.exonSpans().stream().map(BaseRegion::toString).collect(Collectors.joining(ITEM_DELIM)));
        }))
        {
            for(ContigEntry entry : entries)
            {
                writer.writeRow(entry);
            }
        }

        TARS_LOGGER.info("wrote {} contig entries to {}", entries.size(), filename);
    }

    public static List<ContigEntry> read(final String filename)
    {
        List<ContigEntry> entries = new ArrayList<>();

        try(DelimFileReader reader = new DelimFileReader(filename))
        {
            for(DelimFileReader.Row row : reader)
            {
                // ContigStart 0 marks a single-exon or N-masked transcript: exons only, no contig region
                int contigStart = Integer.parseInt(row.get(Column.ContigStart));
                ChrBaseRegion contigRegion = contigStart == 0 ? null : new ChrBaseRegion(
                        row.get(Column.ContigName), contigStart, Integer.parseInt(row.get(Column.ContigEnd)));
                entries.add(new ContigEntry(
                        contigRegion,
                        row.get(Column.GeneId),
                        row.get(Column.GeneName),
                        row.get(Column.TransName),
                        row.get(Column.Chromosome),
                        Integer.parseInt(row.get(Column.Strand)),
                        decodeSpans(row.get(Column.ExonSpans))));
            }
        }

        TARS_LOGGER.info("loaded {} contig entries from {}", entries.size(), filename);
        return entries;
    }

    private static List<BaseRegion> decodeSpans(final String encoded)
    {
        List<BaseRegion> spans = new ArrayList<>();
        for(String token : encoded.split(ITEM_DELIM))
        {
            String[] parts = token.split(SPAN_DELIM);
            spans.add(new BaseRegion(Integer.parseInt(parts[0]), Integer.parseInt(parts[1])));
        }
        return spans;
    }
}
