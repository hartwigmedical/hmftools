package com.hartwig.hmftools.redux.methyl;

import static java.lang.Math.round;

import com.hartwig.hmftools.common.genome.region.Orientation;

public class MutationData
{
    public final String Alt;
    public final Orientation Orient;
    public int Count;
    public int TotalBaseQual;

    public MutationData(final String alt, final Orientation orient)
    {
        Alt = alt;
        Orient = orient;
        Count = 0;
        TotalBaseQual = 0;
    }

    public byte averageBaseQual()
    {
        return Count > 0 ? (byte) round(TotalBaseQual / (double)Count) : 0;
    }

    public void addCount(final byte baseQual)
    {
        ++Count;
        TotalBaseQual += baseQual;
    }
}
