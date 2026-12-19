package com.hartwig.hmftools.esvee.prep;

import static java.lang.Math.abs;

import static com.hartwig.hmftools.esvee.assembly.AssemblyConfig.SV_LOGGER;
import static com.hartwig.hmftools.esvee.prep.PrepConstants.BAM_RECORD_SAMPLE_ID_TAG;
import static com.hartwig.hmftools.esvee.prep.types.ReadType.REMOTE_SUPPORT;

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

    // a cache of read groups found from each chr-partition to help retrieve complete fragments (ie expected reads within a group)
    // when a new chr-partition completes, the following steps are done:
    // - record that the chr-partition has been processed (in mProcessedPartitions)

    private final Map<String,CachedReadGroup> mCachedReadGroups;

    private final PerformanceCounter mPerfCounter;

    private int mLastSnapshotCount;
    private final boolean mLogReadIds;

    public SpanningReadCache(final PrepConfig config)
    {
        mConfig = config;
        mCachedReadGroups = Maps.newHashMap();
        mLogReadIds = !mConfig.LogReadIds.isEmpty();

        mLastSnapshotCount = 0;
        mPerfCounter = new PerformanceCounter("SpanningReads");
    }

    private static final int LOG_CACH_DIFF = 50000;

    public synchronized void processSpanningReadGroups(final List<ReadGroup> junctionGroups, final List<ReadGroup> candidateGroups)
    {
        List<CachedReadGroup> completedGroups = Lists.newArrayList();

        for(ReadGroup readGroup : junctionGroups)
        {
            CachedReadGroup existingReadGroup = mCachedReadGroups.get(readGroup.id());

            if(mLogReadIds && mConfig.LogReadIds.contains(readGroup.id()))
            {
                SV_LOGGER.debug("specific junction readGroup({}) in spanning cache", readGroup);
            }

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

        for(ReadGroup readGroup : candidateGroups)
        {
            if(mLogReadIds && mConfig.LogReadIds.contains(readGroup.id()))
            {
                SV_LOGGER.debug("specific candidate readGroup({}) in spanning cache", readGroup);
            }

            CachedReadGroup existingReadGroup = mCachedReadGroups.get(readGroup.id());

            if(existingReadGroup != null)
            {
                existingReadGroup.addReadInfos(readGroup.deriveReadInfo());

                if(existingReadGroup.isComplete())
                    completedGroups.add(existingReadGroup);

                readGroup.reads().forEach(x -> x.setReadType(REMOTE_SUPPORT));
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

    public synchronized void logStats()
    {
        if(!mConfig.PerfDebug)
            return;

        logCacheCount(true);
        mPerfCounter.logStats();
    }

    public void purgeGroups(boolean checkSpecificRegions)
    {
        List<String> purgeGroupIds = Lists.newArrayList();

        int completeGroups = 0;
        int nonSpecificRegionGroups = 0;

        for(CachedReadGroup readGroup : mCachedReadGroups.values())
        {
            if(readGroup.isComplete())
            {
                purgeGroupIds.add(readGroup.ReadId);
                ++completeGroups;
                continue;
            }

            if(checkSpecificRegions)
            {
                boolean allOutsideSpecificRegions = true;

                for(ReadInfo read : readGroup.Reads)
                {
                    if(read.Received)
                        continue;

                    if(mConfig.SpecificChrRegions.includePosition(read.Chromosome, read.PosStart))
                    {
                        allOutsideSpecificRegions = false;
                        break;
                    }
                }

                if(allOutsideSpecificRegions)
                {
                    ++nonSpecificRegionGroups;
                    purgeGroupIds.add(readGroup.ReadId);
                }
            }
        }

        if(purgeGroupIds.isEmpty())
            return;

        purgeGroupIds.forEach(x -> mCachedReadGroups.remove(x));

        SV_LOGGER.debug("spanning cache purged groups({} complete={} non-region={}) remaining({})",
                completeGroups + nonSpecificRegionGroups, completeGroups, nonSpecificRegionGroups, mCachedReadGroups.size());
    }

    public void logFinalCounts()
    {
        int cachedGroupCount = mCachedReadGroups.size();

        int totalMissingMates = 0;
        int totalMissingSupps = 0;
        int groupOnlyMissingMate = 0;
        int groupOnlyMissingSupp = 0;

        for(CachedReadGroup readGroup : mCachedReadGroups.values())
        {
            if(readGroup.isComplete())
                continue;

            int missingSupps = 0;
            boolean missingMate = false;

            for(ReadInfo read : readGroup.Reads)
            {
                if(read.Supplementary)
                {
                    ++missingSupps;
                }
                else
                {
                    missingMate = true;
                }
            }

            if(missingMate && missingSupps == 0)
                ++groupOnlyMissingMate;
            else if(!missingMate && missingSupps > 0)
                ++groupOnlyMissingSupp;

            if(missingMate)
                ++totalMissingMates;

            totalMissingSupps += missingSupps;
        }

        SV_LOGGER.info("spanning cache final counts: groups({} missingMate={} missingSupp={}) total missing(mate={} supp={})",
                cachedGroupCount, groupOnlyMissingMate, groupOnlyMissingSupp, totalMissingMates, totalMissingSupps);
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
