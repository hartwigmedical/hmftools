package com.hartwig.hmftools.tars.common;

import java.util.List;

import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;

import org.jetbrains.annotations.Nullable;

public record ContigEntry(
        @Nullable ChrBaseRegion contigRegion,
        String geneId,
        String geneName,
        String transName,
        String chromosome,
        int strand,
        List<BaseRegion> exonSpans)
{
    // single-exon and N-masked transcripts: exons only, no entry in the transcriptome
    public static ContigEntry annotationOnly(
            final String geneId, final String geneName, final String transName, final String chromosome,
            final int strand, final List<BaseRegion> exonSpans)
    {
        return new ContigEntry(null, geneId, geneName, transName, chromosome, strand, exonSpans);
    }
}
