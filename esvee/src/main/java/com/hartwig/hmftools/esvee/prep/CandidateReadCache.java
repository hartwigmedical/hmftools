package com.hartwig.hmftools.esvee.prep;

import static java.lang.Math.abs;
import static java.lang.String.format;

import static com.hartwig.hmftools.esvee.assembly.AssemblyConfig.SV_LOGGER;

import java.util.List;
import java.util.Map;
import java.util.Set;

import com.google.common.annotations.VisibleForTesting;
import com.google.common.collect.Lists;
import com.google.common.collect.Maps;
import com.google.common.collect.Sets;
import com.hartwig.hmftools.esvee.prep.types.PrepRead;
import com.hartwig.hmftools.esvee.prep.types.ReadGroup;

public class CandidateReadCache
{
    // class only used for testing when not writing candidate reads to the cached BAMs
    private final Map<String,Map<String,CachedReadGroup>> mCandidatePartitionGroups; // keyed by chromosome-partition then readId

    public CandidateReadCache()
    {
        mCandidatePartitionGroups = Maps.newHashMap();

    }

    public int processJunctionRead(final ReadGroup readGroup, final String sourceChrPartition)
    {
        Map<String,CachedReadGroup> cachedReadGroups = mCandidatePartitionGroups.get(sourceChrPartition);

        if(cachedReadGroups == null)
            return 0;

        CachedReadGroup cachedReadGroup = cachedReadGroups.get(readGroup.id());

        if(cachedReadGroup == null)
            return 0;

        cachedReadGroup.Reads.forEach(x -> readGroup.addRead(x));
        cachedReadGroup.Reads.clear();

        cachedReadGroups.remove(readGroup.id());

        // also purge from other remote partitions
        for(String otherRemotePartitions : cachedReadGroup.Partitions)
        {
            if(!otherRemotePartitions.equals(sourceChrPartition))
            {
                Map<String,CachedReadGroup> otherReadGroups = mCandidatePartitionGroups.get(otherRemotePartitions);

                if(otherReadGroups == null)
                    continue;

                otherReadGroups.remove(readGroup.id());
            }
        }

        return cachedReadGroup.Reads.size();
    }

    public void processCandidateReads(final List<String> unprocessedPartitions, final ReadGroup readGroup)
    {
        CachedReadGroup cachedReadGroup = null;

        // search all remote partitions for an existing group to add these reads to
        List<String> matchedPartitions = Lists.newArrayList();

        for(String remotePartition : readGroup.remotePartitions())
        {
            Map<String, CachedReadGroup> cachedReadGroups = mCandidatePartitionGroups.get(remotePartition);

            if(cachedReadGroups == null)
                continue;

            if(cachedReadGroup == null)
            {
                cachedReadGroup = cachedReadGroups.get(readGroup.id());

                if(cachedReadGroup != null)
                    matchedPartitions.add(remotePartition);
            }
            else
            {
                if(cachedReadGroups.containsKey(readGroup.id()))
                    matchedPartitions.add(remotePartition);
            }
        }

        if(cachedReadGroup == null)
        {
            cachedReadGroup = new CachedReadGroup(readGroup.id());
        }

        cachedReadGroup.Reads.addAll(readGroup.reads());
        cachedReadGroup.Partitions.addAll(readGroup.remotePartitions());

        // finally ensure each remote unprocessed partition has a link to this cached group
        for(String remotePartition : readGroup.remotePartitions())
        {
            if(!unprocessedPartitions.contains(remotePartition))
                continue;

            if(matchedPartitions.contains(remotePartition))
                continue;

            Map<String,CachedReadGroup> cachedReadGroups = mCandidatePartitionGroups.get(remotePartition);

            if(cachedReadGroups == null)
            {
                cachedReadGroups = Maps.newHashMap();
                mCandidatePartitionGroups.put(remotePartition, cachedReadGroups);
            }

            cachedReadGroups.put(readGroup.id(), cachedReadGroup);
        }
    }

    public int purgePartition(final String chrPartition, final Set<String> processedPartitions)
    {
        // returns number of purged read IDs
        Map<String,CachedReadGroup> cachedReadGroups = mCandidatePartitionGroups.get(chrPartition);

        if(cachedReadGroups == null)
            return 0;

        mCandidatePartitionGroups.remove(chrPartition);

        // purge any group without unprocessed partitions
        Set<String> purgedGroupReadIds = Sets.newHashSet();
        for(CachedReadGroup cachedReadGroup : cachedReadGroups.values())
        {
            if(cachedReadGroup.Partitions.stream().noneMatch(x -> !processedPartitions.contains(x)))
                purgedGroupReadIds.add(cachedReadGroup.ReadId);
        }

        purgedGroupReadIds.forEach(x -> cachedReadGroups.remove(x));
        return purgedGroupReadIds.size();
    }

    public int cachedReadCount()
    {
        // read groups spanning multiple partitions will be double-counted, but ignore this
        return mCandidatePartitionGroups.values().stream()
                .mapToInt(x -> x.values().stream().mapToInt(y -> y.Reads.size()).sum()).sum();
    }

    @VisibleForTesting
    public void reset()
    {
        mCandidatePartitionGroups.clear();
    }

    @VisibleForTesting
    public int getCachedReadsCount(final String readId)
    {
        Set<CachedReadGroup> cachedReadGroups = Sets.newHashSet();

        mCandidatePartitionGroups.values().stream()
                .filter(x -> readId == null || x.containsKey(readId))
                .forEach(x -> x.values().forEach(y -> cachedReadGroups.add(y)));

        return cachedReadGroups.stream().mapToInt(x -> x.Reads.size()).sum();
    }

    private class CachedReadGroup
    {
        public final String ReadId;
        public final List<PrepRead> Reads;
        public final Set<String> Partitions;

        public CachedReadGroup(final String readId)
        {
            ReadId = readId;
            Reads = Lists.newArrayList();
            Partitions = Sets.newHashSet();
        }

        public String toString()
        {
            return format("reads(%s) partitions(%s) id(%s)", Reads.size(), ReadId, Partitions);
        }
    }

}
