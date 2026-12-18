package com.hartwig.hmftools.esvee.prep;

import static java.lang.String.format;

import java.util.List;

import com.google.common.collect.Lists;

import htsjdk.samtools.SAMRecord;

public class CachedReadGroup
{
    public final String ReadId;
    public final int BamIndex;
    public final List<ReadInfo> Reads;

    public CachedReadGroup(final String readId, final int bamIndex)
    {
        ReadId = readId;
        BamIndex = bamIndex;
        Reads = Lists.newArrayList();
    }

    public void addReadInfos(final List<ReadInfo> readInfos)
    {
        for(ReadInfo readInfo : readInfos)
        {
            ReadInfo matched = Reads.stream().filter(x -> x.matches(readInfo)).findFirst().orElse(null);

            if(matched != null)
            {
                matched.Received |= readInfo.Received;
            }
            else
            {
                Reads.add(readInfo);
            }
        }
    }

    public void addReadInfo(final SAMRecord read)
    {
        ReadInfo readInfo = new ReadInfo(read);

        ReadInfo matched = Reads.stream().filter(x -> x.matches(readInfo)).findFirst().orElse(null);

        if(matched != null)
            matched.Received = true;
    }

    public boolean hasReceivedRead(final SAMRecord read) { return Reads.stream().anyMatch(x -> x.matches(read) && x.Received); }

    public boolean isComplete()
    {
        return Reads.stream().allMatch(x -> x.Received);
    }
    public int pendingCount() { return (int)Reads.stream().filter(x -> !x.Received).count(); }

    public String toString() { return format("%d: %s reads(%d) pending(%d)", BamIndex, ReadId, Reads.size(), pendingCount()); }

}
