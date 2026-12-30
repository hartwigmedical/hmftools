package com.hartwig.hmftools.common.cider;

public record Cdr3Sequence(
        String cdr3Seq,
        String cdr3AA,
        String locus,
        String filter,
        String blastnStatus,
        int minHighQualBaseReads,
        int assignedReads,
        boolean inFrame,
        boolean containsStop
)
{
}
