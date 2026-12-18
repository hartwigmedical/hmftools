package com.hartwig.hmftools.esvee.prep;

import static com.hartwig.hmftools.esvee.assembly.AssemblyConfig.SV_LOGGER;
import static com.hartwig.hmftools.esvee.prep.PrepConstants.BAM_RECORD_SAMPLE_ID_TAG;

import java.io.File;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.concurrent.Callable;
import java.util.stream.Collectors;

import com.google.common.collect.Lists;
import com.google.common.collect.Maps;
import com.hartwig.hmftools.common.bam.BamSlicer;
import com.hartwig.hmftools.common.perf.TaskExecutor;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.esvee.prep.types.PrepRead;
import com.hartwig.hmftools.esvee.prep.types.ReadGroup;
import com.hartwig.hmftools.esvee.prep.types.ReadGroupStatus;
import com.hartwig.hmftools.esvee.prep.types.ReadType;

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;

public class RemoteReadSlicer
{
    private final PrepConfig mConfig;
    private final ResultsWriter mResultsWriter;
    private final Map<String,CachedReadGroup> mReadGroupsMap;

    private String mCurrentSampleId;

    public RemoteReadSlicer(
            final PrepConfig config, final ResultsWriter resultsWriter, final Map<String,CachedReadGroup> readGroups)
    {
        mConfig = config;
        mResultsWriter = resultsWriter;
        mReadGroupsMap = readGroups;
    }

    public void extractRemoteReads()
    {
        // slice each BAM in turn
        int totalMatched = 0;

        int expectedMatches = mReadGroupsMap.values().stream().mapToInt(x -> x.pendingCount()).sum();

        for(int bamIndex = 0; bamIndex < mConfig.BamFiles.size(); ++bamIndex)
        {
            SamReader samReader = SamReaderFactory.makeDefault()
                    .validationStringency(mConfig.BamStringency)
                    .referenceSequence(new File(mConfig.RefGenomeFile)).open(new File(mConfig.BamFiles.get(bamIndex)));

            // organise into efficient slices
            List<ChrBaseRegion> remoteRegions = collateRemoteReadRegions(bamIndex);

            if(remoteRegions.isEmpty())
                continue;

            List<RemoteRegionSliceTask> sliceTasks = remoteRegions.stream()
                    .map(x -> new RemoteRegionSliceTask(samReader, x, mResultsWriter)).collect(Collectors.toList());

            SV_LOGGER.info("bam({}) slicing {} remote regions", bamIndex, remoteRegions.size());

            mCurrentSampleId = mConfig.SampleIds.get(bamIndex);

            List<Callable<Void>> callableList = sliceTasks.stream().collect(Collectors.toList());

            if(!TaskExecutor.executeTasks(callableList, mConfig.Threads))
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

    private static final int REGION_CONSOLIDATION_DISTANCE = 300;

    private List<ChrBaseRegion> collateRemoteReadRegions(int bamIndex)
    {
        Map<String,List<BaseRegion>> chrBaseRegions = Maps.newHashMap();

        for(CachedReadGroup readGroup : mReadGroupsMap.values())
        {
            if(readGroup.BamIndex != bamIndex)
                continue;

            for(ReadInfo read : readGroup.Reads)
            {
                if(read.Received)
                    continue;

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

    private class RemoteRegionSliceTask implements Callable<Void>
    {
        private final SamReader mSamReader;
        private final ChrBaseRegion mRegion;
        private final ResultsWriter mResultsWriter;

        private final List<ReadGroup> mMatchedReadGroups;
        private int mMatchedReads;

        public RemoteRegionSliceTask(final SamReader samReader, final ChrBaseRegion region, final ResultsWriter resultsWriter)
        {
            mRegion = region;
            mSamReader = samReader;
            mResultsWriter = resultsWriter;

            mMatchedReadGroups = Lists.newArrayList();
            mMatchedReads = 0;
        }

        private static final int READ_GROUP_FLUSH = 1000;

        @Override
        public Void call()
        {
            SV_LOGGER.trace("region({}) slicing for remote reads", mRegion);

            BamSlicer bamSlicer = new BamSlicer(0, true, true, false);

            bamSlicer.slice(mSamReader, mRegion, this::processSamRecord);

            mResultsWriter.writeReadGroups(mMatchedReadGroups);
            mMatchedReadGroups.clear();

            SV_LOGGER.trace("region({}) remote slice matched {} reads", mRegion, mMatchedReads);

            return null;
        }

        public int matchedReads() { return mMatchedReads; }

        private void processSamRecord(final SAMRecord record)
        {
            if(!mConfig.LogReadIds.isEmpty() && mConfig.LogReadIds.contains(record.getReadName()))
            {
                SV_LOGGER.debug("remote read matched");
            }

            CachedReadGroup cachedReadGroup = mReadGroupsMap.get(record.getReadName());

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
            read.setReadType(ReadType.CANDIDATE_SUPPORT);

            ReadGroup readGroup = new ReadGroup(read);
            readGroup.setGroupState(ReadGroupStatus.INCOMPLETE); // TODO: now irrelevant or needs changing
            mMatchedReadGroups.add(readGroup);

            if(mMatchedReadGroups.size() >= READ_GROUP_FLUSH)
            {
                mResultsWriter.writeReadGroups(mMatchedReadGroups);
                mMatchedReadGroups.clear();
            }
        }
    }
}
