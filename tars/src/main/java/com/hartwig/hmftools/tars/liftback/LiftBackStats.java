package com.hartwig.hmftools.tars.liftback;

// Read counts from one worker, summed across workers for the summary file.
public class LiftBackStats
{
    public long RecordsSeen;
    public long MappedPrimaries;
    public long LiftFailed;
    public long UnmappedExcludedRegion;
    public long UnmappedOverCap;
    public long UnmappedLowAlignmentScore;

    public void add(final LiftBackStats other)
    {
        RecordsSeen += other.RecordsSeen;
        MappedPrimaries += other.MappedPrimaries;
        LiftFailed += other.LiftFailed;
        UnmappedExcludedRegion += other.UnmappedExcludedRegion;
        UnmappedOverCap += other.UnmappedOverCap;
        UnmappedLowAlignmentScore += other.UnmappedLowAlignmentScore;
    }
}
