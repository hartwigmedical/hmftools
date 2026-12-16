package com.hartwig.hmftools.esvee.prep;

import static java.lang.Math.abs;

import static com.hartwig.hmftools.esvee.assembly.AssemblyConfig.SV_LOGGER;

import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.Collectors;

import com.google.common.annotations.VisibleForTesting;
import com.google.common.collect.Maps;
import com.google.common.collect.Sets;
import com.hartwig.hmftools.common.perf.PerformanceCounter;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.esvee.prep.types.ReadGroup;
import com.hartwig.hmftools.esvee.prep.types.PrepRead;

public class SpanningReadCache
{
    private final PrepConfig mConfig;
    private final int mPartitionSize;

    // a cache of read groups found from each chr-partition to help retrieve complete fragments (ie expected reads within a group)
    // when a new chr-partition completes, the following steps are done:
    // - record that the chr-partition has been processed (in mProcessedPartitions)
    // for read groups that support a junction:
    // - pick up any cached candidate or supplementary reads, which then will be written to file
    // - for the group's unprocessed remote partitions, cache the readId to aid with identifying expected reads
    // for read groups with only candidate / supplementary reads
    // - if no unprocessed partitions then drop immediately
    // - otherwise cache as now (ie source partition and readId)

    private final Map<String,Set<String>> mJunctionPartitionReadIds;

    private final PerformanceCounter mPerfCounter;
    private final Set<String> mProcessedPartitions;

    private int mLastSnapshotCount;
    private int mMatchedCandidates;
    private int mPurgedCandidates;
    private final CandidateBamWriter mCandidateBamWriter;

    private final CandidateReadCache mCandidateReadCache; // only required when not writing candidate reads to temporary BAM

    public SpanningReadCache(final PrepConfig config)
    {
        mConfig = config;
        mPartitionSize = config.PartitionSize;
        mJunctionPartitionReadIds = Maps.newHashMap();
        mProcessedPartitions = Sets.newHashSet();
        mLastSnapshotCount = 0;
        mMatchedCandidates = 0;
        mPurgedCandidates = 0;
        mCandidateBamWriter = new CandidateBamWriter(config);
        mPerfCounter = new PerformanceCounter("SpanningReads");
        mCandidateReadCache = new CandidateReadCache();
    }

    private static final String CHR_PARTITION_DELIM = "_";
    private static final int LOG_CACH_DIFF = 50000;

    public CandidateBamWriter candidateBamWriter() { return mCandidateBamWriter; }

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

    public synchronized Set<String> getExpectedReadIds(final ChrBaseRegion partitionRegion)
    {
        String chrPartition = chrPartition(partitionRegion.Chromosome, partitionRegion.start());
        Set<String> expectedReadIds = mJunctionPartitionReadIds.get(chrPartition);
        return expectedReadIds != null ? Sets.newHashSet(expectedReadIds) : Collections.emptySet();
    }

    public synchronized void processSpanningReadGroups(final ChrBaseRegion partitionRegion, final Map<String,ReadGroup> spanningGroups)
    {
        mPerfCounter.start();

        String sourceChrPartition = chrPartition(partitionRegion.Chromosome, partitionRegion.start());
        mProcessedPartitions.add(sourceChrPartition);

        // called under sync so thread-safe
        Set<String> expectedReadIds = mJunctionPartitionReadIds.get(partitionRegion);

        // look for reads which have already been found (and therefore written)
        for(Map.Entry<String,ReadGroup> entry : spanningGroups.entrySet())
        {
            ReadGroup readGroup = entry.getValue();

            List<String> unprocessedPartitions = readGroup.remotePartitions().stream()
                    .filter(x -> !mProcessedPartitions.contains(x))
                    .filter(x -> mConfig.SpecificChrRegions.Chromosomes.isEmpty() || !ignoreChromosome(chrFromChrPartition(x)))
                    .collect(Collectors.toList());

            if(readGroup.conditionalOnRemoteReads())
            {
                processCandidateReads(unprocessedPartitions, readGroup);
            }
            else
            {
                processJunctionRead(unprocessedPartitions, readGroup, sourceChrPartition);
            }
        }

        // purge any cached candidate reads and junction readIds which are no longer relevant
        purgePartition(sourceChrPartition);

        logCacheCount(false);

        mPerfCounter.stop();
    }

    private void processJunctionRead(
            final List<String> unprocessedPartitions, final ReadGroup readGroup, final String sourceChrPartition)
    {
        PrepRead read = readGroup.reads().get(0);

        if(ignoreChromosome(read.Chromosome))
            return;

        if(mConfig.UseCacheBam)
        {
            mCandidateBamWriter.addJunctionReadId(readGroup.remotePartitions(), readGroup.id());
        }
        else
        {
            mMatchedCandidates += mCandidateReadCache.processJunctionRead(readGroup, sourceChrPartition);
        }

        // only store this junction readId if other remote unprocessed partitions within this same read group are expected
        if(unprocessedPartitions.isEmpty())
            return;

        // store the junction group's readId against each unprocessed partition, to use to capture expected reads
        for(String unprocessedPartition : unprocessedPartitions)
        {
            Set<String> readIds = mJunctionPartitionReadIds.get(unprocessedPartition);

            if(readIds == null)
            {
                readIds = Sets.newHashSet();
                mJunctionPartitionReadIds.put(unprocessedPartition, readIds);
            }

            readIds.add(readGroup.id());
        }
    }

    private void processCandidateReads(final List<String> unprocessedPartitions, final ReadGroup readGroup)
    {
        // write all candidate groups (not already identified as expected from a prior junction group) to the cache

        // NOTE: previously the unprocessed partition state was checked, and the read group dropped if its remote partition(s) had
        // already been processed, but this opened up race conditions

        if(readGroup.reads().stream().allMatch(x -> ignoreChromosome(x.Chromosome)))
            return;

        if(mConfig.UseCacheBam)
        {
            readGroup.reads().forEach(x -> mCandidateBamWriter.writeCandidateRead(x));
        }
        else
        {
            mCandidateReadCache.processCandidateReads(unprocessedPartitions, readGroup);
        }
    }

    private void purgePartition(final String chrPartition)
    {
        mJunctionPartitionReadIds.remove(chrPartition); // no further value

        if(!mConfig.UseCacheBam)
        {
            mPurgedCandidates += mCandidateReadCache.purgePartition(chrPartition, mProcessedPartitions);
        }
    }

    private void logCacheCount(boolean forceLog)
    {
        if(mConfig.UseCacheBam)
        {
            if(!forceLog)
                return;

            int junctionReadIds = mJunctionPartitionReadIds.values().stream().mapToInt(x -> x.size()).sum();

            SV_LOGGER.info("spanning cache partition processed({}) junctionIds({})", mProcessedPartitions.size(), junctionReadIds);
            return;
        }

        // read groups spanning multiple partitions will be double-counted, but ignore this
        int newCount = mCandidateReadCache.cachedReadCount();

        if(abs(newCount - mLastSnapshotCount) > LOG_CACH_DIFF || forceLog)
        {
            int junctionReadIds = mJunctionPartitionReadIds.values().stream().mapToInt(x -> x.size()).sum();

            SV_LOGGER.info("spanning cache partition processed({}) candidates cached({} -> {} matched={} purged={}) junctionIds({})",
                    mProcessedPartitions.size(), mLastSnapshotCount, newCount, mMatchedCandidates, mPurgedCandidates, junctionReadIds);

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
    public Map<String,Set<String>> junctionPartitionReadIdsMap() { return mJunctionPartitionReadIds; }

    @VisibleForTesting
    public void reset()
    {
        mCandidateReadCache.reset();
        mJunctionPartitionReadIds.clear();
        mProcessedPartitions.clear();
    }

    @VisibleForTesting
    public int getCachedReadsCount(final String readId)
    {
        return mCandidateReadCache.getCachedReadsCount(readId);
    }
}
