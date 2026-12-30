package com.hartwig.hmftools.common.cider;

public record Cdr3LocusSummary(
        String locus,
        int readsUsed,
        int readsTotal,
        boolean downSampled,
        int sequences,
        int passSequences
)
{
}
