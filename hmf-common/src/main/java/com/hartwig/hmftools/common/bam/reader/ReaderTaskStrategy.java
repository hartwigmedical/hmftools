package com.hartwig.hmftools.common.bam.reader;

// Parameters controlling how nearby regions are grouped into thread tasks.
// Each task has a setup overhead, so it can be efficient to group queries together.
// However, scanning large gaps between regions may be inefficient.
// Particularly for BAM, htsjdk decodes gaps between queries even if they span multiple index bins, which is inefficient.
public record ReaderTaskStrategy(
        int bamMaxGapBases,
        int bamMaxTaskBases,
        long cramMaxGapBytes,
        long cramMaxTaskBytes
)
{
    public static final ReaderTaskStrategy DEFAULT = new ReaderTaskStrategy(10_000, 1_000_000, 1_000_000L, 10_000_000L);

    public ReaderTaskStrategy
    {
        if(bamMaxGapBases < 0 || bamMaxTaskBases <= 0 || cramMaxGapBytes < 0 || cramMaxTaskBytes <= 0)
        {
            throw new IllegalArgumentException();
        }
    }
}
