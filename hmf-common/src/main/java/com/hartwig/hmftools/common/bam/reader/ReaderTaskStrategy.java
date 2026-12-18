package com.hartwig.hmftools.common.bam.reader;

// Parameters controlling how nearby regions are grouped into thread tasks.
// Each task has a setup overhead, so it can be efficient to group queries together.
// However, scanning large gaps between regions may be inefficient.
// For BAM, records in the larger index bins lie throughout a gap, so the reader inflates blocks all along the gap.
public record ReaderTaskStrategy(
        int bamMaxGapBases,
        int bamMaxTaskBases,
        long bamMaxUnmappedTaskBytes,
        long cramMaxGapBytes,
        long cramMaxTaskBytes
)
{
    // Tuned by benchmarks on a MacBook.
    public static final ReaderTaskStrategy DEFAULT = new ReaderTaskStrategy(10_000, 1_000_000, 4_000_000L, 0L, 1_000_000L);

    public ReaderTaskStrategy
    {
        if(bamMaxGapBases < 0 || bamMaxTaskBases <= 0 || bamMaxUnmappedTaskBytes <= 0
                || cramMaxGapBytes < 0 || cramMaxTaskBytes <= 0)
        {
            throw new IllegalArgumentException();
        }
    }
}
