package com.hartwig.hmftools.tars.liftback;

public class LiftBackStats
{
    public long RecordsSeen;
    public long PrimariesSeen;
    public long LiftFailed;
    public long UnmappedExcludedRegion;
    public long UnmappedOverCap;
    public long UnmappedLowAlignmentScore;

    public void add(final LiftBackStats other)
    {
        RecordsSeen += other.RecordsSeen;
        PrimariesSeen += other.PrimariesSeen;
        LiftFailed += other.LiftFailed;
        UnmappedExcludedRegion += other.UnmappedExcludedRegion;
        UnmappedOverCap += other.UnmappedOverCap;
        UnmappedLowAlignmentScore += other.UnmappedLowAlignmentScore;
    }
}
