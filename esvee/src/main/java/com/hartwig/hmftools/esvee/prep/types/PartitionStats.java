package com.hartwig.hmftools.esvee.prep.types;

import static java.lang.String.format;

public class PartitionStats
{
    public long TotalReads;
    public int Junctions;
    public int JunctionFragments;
    public int InitialSupportingFragments;
    public int SupportingFragments;
    public int CompleteGroups;
    public int SpanningGroups;
    public int CandidateGroups;
    public int CandidateMatched;

    public final int[] ReadFilterCounts;

    public PartitionStats()
    {
        TotalReads = 0;
        Junctions = 0;
        JunctionFragments = 0;
        InitialSupportingFragments = 0;
        SupportingFragments = 0;
        CompleteGroups = 0;
        SpanningGroups = 0;
        CandidateGroups = 0;
        CandidateMatched = 0;

        ReadFilterCounts = new int[ReadFilterType.values().length];
    }

    public void add(final PartitionStats other)
    {
        TotalReads += other.TotalReads;
        Junctions += other.Junctions;
        JunctionFragments += other.JunctionFragments;
        InitialSupportingFragments += other.InitialSupportingFragments;
        SupportingFragments += other.SupportingFragments;
        CompleteGroups += other.CompleteGroups;
        SpanningGroups += other.SpanningGroups;
        CandidateGroups += other.CandidateGroups;
        CandidateMatched += other.CandidateMatched;

        for(int i = 0; i < ReadFilterCounts.length; ++i)
        {
            ReadFilterCounts[i] += other.ReadFilterCounts[i];
        }
    }

    public String toString()
    {
        return format("reads(%s) junc(%d) juncFrags(%d) supportFrags(init=%d final=%d) groups(complete=%d span=%d candidate=%d matched=%d)",
                TotalReads, Junctions, JunctionFragments, InitialSupportingFragments, SupportingFragments,
                CompleteGroups, SpanningGroups, CandidateGroups, CandidateMatched);
    }
}
