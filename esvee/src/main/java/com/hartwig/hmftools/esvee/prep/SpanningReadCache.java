package com.hartwig.hmftools.esvee.prep;

import static java.lang.Math.abs;

import static com.hartwig.hmftools.esvee.assembly.AssemblyConfig.SV_LOGGER;
import static com.hartwig.hmftools.esvee.prep.PrepConstants.BAM_RECORD_SAMPLE_ID_TAG;

import java.util.List;
import java.util.Map;

import com.google.common.annotations.VisibleForTesting;
import com.google.common.collect.Lists;
import com.google.common.collect.Maps;
import com.hartwig.hmftools.common.perf.PerformanceCounter;
import com.hartwig.hmftools.esvee.prep.types.ReadGroup;

public class SpanningReadCache
{
    private final PrepConfig mConfig;
    private final int mPartitionSize;

    // a cache of read groups found from each chr-partition to help retrieve complete fragments (ie expected reads within a group)
    // when a new chr-partition completes, the following steps are done:
    // - record that the chr-partition has been processed (in mProcessedPartitions)

    private final Map<String,CachedReadGroup> mCachedReadGroups;

    private final PerformanceCounter mPerfCounter;

    private int mLastSnapshotCount;

    public SpanningReadCache(final PrepConfig config)
    {
        mConfig = config;
        mPartitionSize = config.PartitionSize;
        mCachedReadGroups = Maps.newHashMap();
        mLastSnapshotCount = 0;
        mPerfCounter = new PerformanceCounter("SpanningReads");
    }

    private static final String CHR_PARTITION_DELIM = "_";
    private static final int LOG_CACH_DIFF = 50000;

    public static String formChromosomePartition(final String chromosome, int position, int partitionSize)
    {
        int partition = position / partitionSize;
        return chromosome + CHR_PARTITION_DELIM + partition;
    }

    public static String chrFromChrPartition(final String chrPartition)
    {
        return chrPartition.split(CHR_PARTITION_DELIM, 2)[0];
    }

    private String chrPartition(final String chromosome, int position) { return formChromosomePartition(chromosome, position, mPartitionSize); }

    public synchronized void processSpanningReadGroups(final List<ReadGroup> incompleteReadGroups)
    {
        List<CachedReadGroup> completedGroups = Lists.newArrayList();

        for(ReadGroup readGroup : incompleteReadGroups)
        {
            CachedReadGroup existingReadGroup = mCachedReadGroups.get(readGroup.id());

            if(existingReadGroup != null)
            {
                existingReadGroup.addReadInfos(readGroup.deriveReadInfo());

                if(existingReadGroup.isComplete())
                    completedGroups.add(existingReadGroup);
            }
            else
            {
                int bamIndex = getBamIndex(readGroup);
                CachedReadGroup newReadGroup = new CachedReadGroup(readGroup.id(), bamIndex);
                newReadGroup.addReadInfos(readGroup.deriveReadInfo());
                mCachedReadGroups.put(readGroup.id(), newReadGroup);
            }
        }

        completedGroups.forEach(x -> mCachedReadGroups.remove(x.ReadId));

        // log cache size if changed significantly
        logCacheCount(false);
    }

    private int getBamIndex(final ReadGroup readGroup)
    {
        if(mConfig.SampleIds.size() == 1)
            return 0;

        String sampleId = readGroup.reads().get(0).record().getStringAttribute(BAM_RECORD_SAMPLE_ID_TAG);

        for(int i = 0; i < mConfig.SampleIds.size(); ++i)
        {
            if(mConfig.SampleIds.get(i).equals(sampleId))
                return i;
        }

        return -1;
    }

    private void logCacheCount(boolean forceLog)
    {
        // read groups spanning multiple partitions will be double-counted, but ignore this
        int newCount = mCachedReadGroups.size();

        if(abs(newCount - mLastSnapshotCount) > LOG_CACH_DIFF || forceLog)
        {
            SV_LOGGER.info("spanning cache fragments({} -> {})", mLastSnapshotCount, newCount);
            mLastSnapshotCount = newCount;
        }
    }

    private boolean ignoreChromosome(final String chrPartition)
    {
        if(mConfig.SpecificChrRegions.Chromosomes.isEmpty())
            return false;

        String chromosome = chrFromChrPartition(chrPartition);
        return !mConfig.SpecificChrRegions.Chromosomes.contains(chromosome);
    }

    public synchronized void logStats()
    {
        if(!mConfig.PerfDebug)
            return;

        logCacheCount(true);
        mPerfCounter.logStats();
    }

    @VisibleForTesting
    public Map<String,CachedReadGroup> cachedReadGroups() { return mCachedReadGroups; }

    @VisibleForTesting
    public void reset()
    {
        mCachedReadGroups.clear();
    }

    @VisibleForTesting
    public int getCachedFragmentCount()
    {
        return mCachedReadGroups.size();
    }
}
