package com.hartwig.hmftools.esvee.prep;

import static java.lang.Math.abs;
import static java.lang.Math.min;

import static com.hartwig.hmftools.common.perf.TaskExecutor.runThreadTasks;
import static com.hartwig.hmftools.esvee.assembly.AssemblyConfig.SV_LOGGER;
import static com.hartwig.hmftools.esvee.prep.PrepConstants.BAM_RECORD_SAMPLE_ID_TAG;

import java.io.File;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.NoSuchElementException;
import java.util.Queue;
import java.util.concurrent.Callable;
import java.util.concurrent.ConcurrentLinkedQueue;
import java.util.stream.Collectors;

import com.google.common.collect.Lists;
import com.google.common.collect.Maps;
import com.hartwig.hmftools.common.bam.BamSlicer;
import com.hartwig.hmftools.common.perf.TaskExecutor;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.esvee.prep.types.PrepRead;
import com.hartwig.hmftools.esvee.prep.types.ReadGroup;
import com.hartwig.hmftools.esvee.prep.types.ReadType;

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;

public class RemoteReadSlicer
{
    private final PrepConfig mConfig;
    private final ResultsWriter mResultsWriter;
    private final Map<String,CachedReadGroup> mReadGroupsMap;

    private final Map<String,CachedReadGroup> mBamReadGroupsMap;

    private String mCurrentSampleId;

    public RemoteReadSlicer(
            final PrepConfig config, final ResultsWriter resultsWriter, final Map<String,CachedReadGroup> readGroups)
    {
        mConfig = config;
        mResultsWriter = resultsWriter;
        mReadGroupsMap = readGroups;

        mBamReadGroupsMap = Maps.newHashMap();
    }

    public void extractRemoteReads()
    {
        // slice each BAM in turn
        int totalMatched = 0;

        int expectedMatches = mReadGroupsMap.values().stream().mapToInt(x -> x.pendingCount()).sum();

        for(int bamIndex = 0; bamIndex < mConfig.BamFiles.size(); ++bamIndex)
        {
            String bamFile = mConfig.BamFiles.get(bamIndex);
            mCurrentSampleId = mConfig.SampleIds.get(bamIndex);

            // organise into efficient slices
            List<ChrBaseRegion> remoteRegions = collateRemoteReadRegions(bamIndex);

            if(remoteRegions.isEmpty())
                continue;

            SV_LOGGER.info("sample({}) slicing {} remote regions for {} reads",
                    mConfig.SampleIds.get(bamIndex), remoteRegions.size(), mBamReadGroupsMap.size());

            Queue<ChrBaseRegion> regionsQueue = new ConcurrentLinkedQueue<>();
            remoteRegions.forEach(x -> regionsQueue.add(x));

            int taskCount = min(remoteRegions.size(), mConfig.Threads);
            List<RemoteRegionSliceTask> sliceTasks = Lists.newArrayList();

            for(int i = 0; i < taskCount; ++i)
            {
                sliceTasks.add(new RemoteRegionSliceTask(bamFile, regionsQueue, mResultsWriter));
            }

            List<Thread> workers = sliceTasks.stream().collect(Collectors.toList());

            if(!runThreadTasks(workers))
                System.exit(1);

            int bamMatched = sliceTasks.stream().mapToInt(x -> x.matchedReads()).sum();

            totalMatched += bamMatched;
        }

        if(totalMatched < expectedMatches)
        {
            SV_LOGGER.warn("totalMatched({}) less than expected({})", totalMatched, expectedMatches);

            int missingCount = 0;

            for(CachedReadGroup readGroup : mReadGroupsMap.values())
            {
                if(readGroup.pendingCount() == 0)
                    continue;

                for(ReadInfo readInfo : readGroup.Reads)
                {
                    if(!readInfo.Received)
                    {
                        SV_LOGGER.debug("candidate read missing: id({}: {}) {}",
                                readGroup.BamIndex, readGroup.ReadId, readInfo);

                        ++missingCount;
                    }
                }

                if(missingCount >= 100)
                    break;
            }
        }

        SV_LOGGER.info("remote region slicing complete");
    }

    private static final int REGION_CONSOLIDATION_DISTANCE = 160;

    private List<ChrBaseRegion> collateRemoteReadRegions(int bamIndex)
    {
        mBamReadGroupsMap.clear();

        Map<String,List<BaseRegion>> chrBaseRegions = Maps.newHashMap();

        for(CachedReadGroup readGroup : mReadGroupsMap.values())
        {
            if(readGroup.BamIndex != bamIndex)
                continue;

            // populate a temporary map with just the remote reads relating to the current BAM
            mBamReadGroupsMap.put(readGroup.ReadId, readGroup);

            for(ReadInfo read : readGroup.Reads)
            {
                if(read.Received)
                    continue;

                if(mConfig.SpecificChrRegions.hasFilters() && !mConfig.SliceOutsideRegions)
                {
                    if(!mConfig.SpecificChrRegions.includePosition(read.Chromosome, read.PosStart))
                        continue;
                }

                List<BaseRegion> baseRegions = chrBaseRegions.get(read.Chromosome);

                if(baseRegions == null)
                {
                    baseRegions = Lists.newArrayList();
                    chrBaseRegions.put(read.Chromosome, baseRegions);
                }

                baseRegions.add(new BaseRegion(read.PosStart, read.PosStart));
            }
        }

        List<ChrBaseRegion> remoteRegions = Lists.newArrayList();

        // merge regions within proximity of each other
        for(Map.Entry<String,List<BaseRegion>> entry : chrBaseRegions.entrySet())
        {
            String chromosome = entry.getKey();

            List<BaseRegion> baseRegions = entry.getValue();

            Collections.sort(baseRegions);

            int index = 0;
            while(index < baseRegions.size() - 1)
            {
                BaseRegion region = baseRegions.get(index);

                int nextIndex = index + 1;
                while(nextIndex < baseRegions.size())
                {
                    BaseRegion nextRegion = baseRegions.get(nextIndex);

                    if(nextRegion.start() > region.end() + REGION_CONSOLIDATION_DISTANCE)
                        break;

                    if(nextRegion.start() <= region.end() + REGION_CONSOLIDATION_DISTANCE)
                    {
                        region.setEnd(nextRegion.end());
                        baseRegions.remove(nextIndex);
                    }
                    else
                    {
                        ++nextIndex;
                    }
                }

                ++index;
            }

            for(BaseRegion region : baseRegions)
            {
                remoteRegions.add(new ChrBaseRegion(chromosome, region.start(), region.end()));
            }
        }

        return remoteRegions;
    }

    private class RemoteRegionSliceTask extends Thread
    {
        private final SamReader mSamReader;
        private final Queue<ChrBaseRegion> mRegionsQueue;
        private ChrBaseRegion mCurrentRegion;
        private final ResultsWriter mResultsWriter;

        private final List<ReadGroup> mMatchedReadGroups;
        private int mMatchedReads;

        public RemoteRegionSliceTask(final String bamFile, final Queue<ChrBaseRegion> regionsQueue, final ResultsWriter resultsWriter)
        {
            mRegionsQueue = regionsQueue;
            mCurrentRegion = null;

            mSamReader = SamReaderFactory.makeDefault()
                    .validationStringency(mConfig.BamStringency)
                    .referenceSequence(new File(mConfig.RefGenomeFile)).open(new File(bamFile));

            mResultsWriter = resultsWriter;

            mMatchedReadGroups = Lists.newArrayList();
            mMatchedReads = 0;

            start();
        }

        private static final int READ_GROUP_FLUSH = 1000;

        public void run()
        {
            while(true)
            {
                try
                {
                    mCurrentRegion = mRegionsQueue.remove();
                }
                catch(NoSuchElementException e)
                {
                    SV_LOGGER.trace("all tasks complete");
                    break;
                }

                SV_LOGGER.trace("region({}) slicing for remote reads", mCurrentRegion);

                BamSlicer bamSlicer = new BamSlicer(0, false, true, false);

                try
                {
                    bamSlicer.slice(mSamReader, mCurrentRegion, this::processSamRecord);
                }
                catch(Throwable e)
                {
                    SV_LOGGER.error("region({}) thread execution error: {}", mCurrentRegion, e.toString());
                    e.printStackTrace();
                    // System.exit(1);
                }

                mResultsWriter.writeReadGroups(mMatchedReadGroups);
                mMatchedReadGroups.clear();

                SV_LOGGER.trace("region({}) remote slice matched {} reads", mCurrentRegion, mMatchedReads);
            }
        }

        public int matchedReads() { return mMatchedReads; }

        private void processSamRecord(final SAMRecord record)
        {
            /*
            if(!mConfig.LogReadIds.isEmpty() && mConfig.LogReadIds.contains(record.getReadName()))
            {
                SV_LOGGER.debug("remote read matched");
            }
            */

            CachedReadGroup cachedReadGroup = mBamReadGroupsMap.get(record.getReadName());

            if(cachedReadGroup == null)
                return;

            // ensure this exact record is missing
            if(cachedReadGroup.hasReceivedRead(record))
                return;

            cachedReadGroup.addReadInfo(record);

            ++mMatchedReads;

            record.setAttribute(BAM_RECORD_SAMPLE_ID_TAG, mCurrentSampleId);
            record.setDuplicateReadFlag(false); // in case Redux has set this inconsistently

            PrepRead read = PrepRead.from(record);
            read.setReadType(ReadType.REMOTE_SUPPORT);

            ReadGroup readGroup = new ReadGroup(read);
            mMatchedReadGroups.add(readGroup);

            if(mMatchedReadGroups.size() >= READ_GROUP_FLUSH)
            {
                mResultsWriter.writeReadGroups(mMatchedReadGroups);
                mMatchedReadGroups.clear();
            }
        }
    }
}
