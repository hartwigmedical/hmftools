package com.hartwig.hmftools.common.bam.reader;

import java.util.List;
import java.util.function.Supplier;

import com.hartwig.hmftools.common.region.ChrBaseRegion;

// Records that start in the regions, or are unplaced unmapped if requested.
public record ReaderRequest(
        List<ChrBaseRegion> regions,
        boolean includeUnmapped,
        boolean includeBaseQuals,
        // Called once per BAM reader task. Each task runs on one thread.
        Supplier<ReaderTaskProcessor> processorFactory)
{
}
