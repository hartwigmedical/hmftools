package com.hartwig.hmftools.common.bam.reader.benchmark;

import java.util.List;

import com.hartwig.hmftools.common.region.ChrBaseRegion;

record ReadSelection(
        List<ChrBaseRegion> regions,
        boolean includeUnmapped
)
{
}
