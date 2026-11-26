package com.hartwig.hmftools.tars.liftback.merge;

public class SupplementaryConfig
{
    public final int MinIntronLength;
    public final int MaxIntronLength;
    public final int MaxSuppMerges;
    public final int MaxSuppReadOverlap;

    public SupplementaryConfig(
            final int minIntronLength, final int maxIntronLength, final int maxSuppMerges, final int maxSuppReadOverlap)
    {
        MinIntronLength = minIntronLength;
        MaxIntronLength = maxIntronLength;
        MaxSuppMerges = maxSuppMerges;
        MaxSuppReadOverlap = maxSuppReadOverlap;
    }
}
