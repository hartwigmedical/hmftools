package com.hartwig.hmftools.common.cider;

import org.jetbrains.annotations.Nullable;

public record Cdr3Sequence(
        String cdr3Seq,
        String cdr3AA,
        String locus,
        String filter,
        String blastnStatus,
        int minHighQualBaseReads,
        int assignedReads,
        boolean inFrame,
        boolean containsStop,
        @Nullable String vGene,
        @Nullable String dGene,
        @Nullable String jGene,
        @Nullable String shmStatus
)
{
}
