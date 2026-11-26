package com.hartwig.hmftools.tars.liftback.translate;

import htsjdk.samtools.Cigar;

public record ContigTranslateResult(
        String chromosome,
        int genomicStart,
        Cigar genomicCigar)
{
}
