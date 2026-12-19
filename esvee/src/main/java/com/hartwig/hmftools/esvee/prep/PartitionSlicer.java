package com.hartwig.hmftools.esvee.prep;

import static com.hartwig.hmftools.common.region.BaseRegion.positionsOverlap;
import static com.hartwig.hmftools.common.region.ExcludedRegions.getPolyGRegion;
import static com.hartwig.hmftools.esvee.assembly.AssemblyConfig.SV_LOGGER;
import static com.hartwig.hmftools.esvee.assembly.LineUtils.hasLineTail;
import static com.hartwig.hmftools.esvee.common.WriteType.PREP_JUNCTION;
import static com.hartwig.hmftools.esvee.prep.PrepConstants.BAM_RECORD_SAMPLE_ID_TAG;
import static com.hartwig.hmftools.esvee.prep.PrepConstants.DEPTH_WINDOW_SIZE;

import java.util.List;
import java.util.stream.Collectors;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.bam.BamSlicer;
import com.hartwig.hmftools.common.perf.PerformanceCounter;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.esvee.prep.types.CombinedStats;
import com.hartwig.hmftools.esvee.prep.types.PartitionStats;
import com.hartwig.hmftools.esvee.prep.types.PrepRead;
import com.hartwig.hmftools.esvee.prep.types.ReadFilterType;
import com.hartwig.hmftools.esvee.prep.types.ReadGroup;
import com.hartwig.hmftools.esvee.prep.types.ReadType;

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;

public class PartitionSlicer
{
    private final PrepConfig mConfig;
    private final ChrBaseRegion mRegion;
    private final SpanningReadCache mSpanningReadCache;
    private final CandidateBam mCandidateWriter;
    private final ResultsWriter mWriter;
    private final ReadFilters mReadFilters;
    private final ChrBaseRegion mFilterRegion;

    private final List<SamReader> mSamReaders;
    private final BamSlicer mBamSlicer;
    private String mCurrentSampleId;

    private final JunctionTracker mJunctionTracker;
    private final DepthTracker mDepthTracker;

    private final PartitionStats mStats;
    private final CombinedStats mCombinedStats;

    private final boolean mLogReadIds;
    private final List<PerformanceCounter> mPerfCounters;

    private enum PerfCounters
    {
        Slice,
        Junctions,
        Total;
    }

    public PartitionSlicer(
            final ChrBaseRegion region, final PrepConfig config, final List<SamReader> samReaders, final BamSlicer bamSlicer,
            final SpanningReadCache spanningReadCache, final CandidateBam candidateWriter, final ResultsWriter writer,
            final CombinedStats combinedStats)
    {
        mConfig = config;
        mReadFilters = config.ReadFiltering;
        mSpanningReadCache = spanningReadCache;
        mCandidateWriter = candidateWriter;
        mWriter = writer;
        mRegion = region;
        mCombinedStats = combinedStats;

        mDepthTracker = new DepthTracker(new BaseRegion(mRegion.start(), mRegion.end()), DEPTH_WINDOW_SIZE);

        mJunctionTracker = new JunctionTracker(mRegion, mConfig, mDepthTracker, mConfig.Hotspots);

        mSamReaders = samReaders;
        mBamSlicer = bamSlicer;

        ChrBaseRegion excludedRegion = getPolyGRegion(mConfig.RefGenVersion);
        mFilterRegion = region.overlaps(excludedRegion) ? excludedRegion : null;

        mStats = new PartitionStats();

        mPerfCounters = Lists.newArrayListWithExpectedSize(3);

        for(PerfCounters pc : PerfCounters.values())
        {
            mPerfCounters.add(pc.ordinal(), new PerformanceCounter(pc.toString()));
        }

        mLogReadIds = !mConfig.LogReadIds.isEmpty();
    }

    public void run()
    {
        SV_LOGGER.debug("processing region({})", mRegion);

        perfCounterStart(PerfCounters.Total);
        perfCounterStart(PerfCounters.Slice);

        for(int i = 0; i < mConfig.SampleIds.size(); ++i)
        {
            SamReader samReader = mSamReaders.get(i);
            mCurrentSampleId = mConfig.SampleIds.get(i);
            mBamSlicer.slice(samReader, mRegion, this::processSamRecord);
        }

        perfCounterStop(PerfCounters.Slice);

        perfCounterStart(PerfCounters.Junctions);

        mJunctionTracker.assignFragments();

        perfCounterStop(PerfCounters.Junctions);

        writeData();

        if(mStats.TotalReads > 0)
        {
            SV_LOGGER.debug("region({}) complete, stats({})", mRegion, mStats.toString());
        }

        perfCounterStop(PerfCounters.Total);

        mCombinedStats.addPartitionStats(mStats);
        mCombinedStats.addDiscordantStats(mJunctionTracker.discordantStats());

        if(mConfig.PerfDebug)
            mPerfCounters.addAll(mJunctionTracker.perfCounters());

        mCombinedStats.addPerfCounters(mPerfCounters);
    }

    private void processSamRecord(final SAMRecord record)
    {
        int readStart = record.getAlignmentStart();

        if(!mRegion.containsPosition(readStart))
            return;

        ++mStats.TotalReads;

        if(mFilterRegion != null)
        {
            if(positionsOverlap(readStart, record.getAlignmentEnd(), mFilterRegion.start(), mFilterRegion.end()))
                return;
        }

        if(mLogReadIds && mConfig.LogReadIds.contains(record.getReadName())) // debugging only
        {
            SV_LOGGER.debug("specific readId({}) coords({}:{}) flags({})",
                    record.getReadName(), record.getReferenceName(), record.getAlignmentStart(), record.getFlags());
        }

        boolean hasLineTail = hasLineTail(record);

        if(mReadFilters.ignoreRead(record, hasLineTail))
        {
            mDepthTracker.processRead(record);
            return;
        }

        record.setAttribute(BAM_RECORD_SAMPLE_ID_TAG, mCurrentSampleId);

        PrepRead read = new PrepRead(record);

        if(hasLineTail)
            read.markLineTail();

        mReadFilters.checkFilters(read);

        if(mConfig.PerfDebug)
        {
            for(ReadFilterType type : ReadFilterType.values())
            {
                if(type.isSet(read.filters()))
                    ++mStats.ReadFilterCounts[type.index()];
            }
        }

        if(read.unfiltered() || read.filters() == ReadFilterType.MIN_MAP_QUAL.flag())
        {
            // allow reads only filtered by low map quality through
            read.setReadType(ReadType.JUNCTION);

            mJunctionTracker.processRead(read);
        }
        else
        {
            processFilteredRead(read);
        }

        mDepthTracker.processRead(record);
    }

    private void processFilteredRead(final PrepRead read)
    {
        // check for any evidence of support for an SV
        boolean isSupportCandidate = mReadFilters.isCandidateSupportingRead(read);

        if(!isSupportCandidate && !mConfig.writeReads())
            return;

        if(isSupportCandidate)
            read.setReadType(ReadType.CANDIDATE_SUPPORT);

        mJunctionTracker.processRead(read);
    }

    private void writeData()
    {
        List<ReadGroup> junctionGroups = mJunctionTracker.formUniqueAssignedGroups();

        int juncGroupCount = junctionGroups.size();

        List<ReadGroup> incompleteGroups = junctionGroups.stream().filter(x -> !x.isComplete()).collect(Collectors.toList());

        List<ReadGroup> candidateGroups = mJunctionTracker.candidateGroups();

        int incompleteGroupCount = incompleteGroups.size();

        int junctionFragments = (int)junctionGroups.stream().filter(x -> x.hasReadType(ReadType.JUNCTION)).count();
        int supportFragments = juncGroupCount - junctionFragments;

        SV_LOGGER.debug("region({}) juncGroups({} incomplete={}) candidates({}) fragments(junc={} support={})",
                mRegion, juncGroupCount, incompleteGroupCount, candidateGroups.size(), junctionFragments, supportFragments);

        if(mConfig.writeReads())
        {
            mSpanningReadCache.processSpanningReadGroups(incompleteGroups, candidateGroups);
            mWriter.writeReadGroups(junctionGroups);

            processCandidateReadGroups(candidateGroups);
        }

        if(mConfig.WriteTypes.contains(PREP_JUNCTION))
        {
            mWriter.writeJunctionData(mRegion.Chromosome, mJunctionTracker.junctions());
        }

        mStats.CompleteGroups += juncGroupCount - incompleteGroupCount;
        mStats.SpanningGroups += incompleteGroupCount;
        mStats.CandidateGroups += candidateGroups.size();
        mStats.Junctions += mJunctionTracker.junctions().size();
        mStats.JunctionFragments += junctionFragments;
        mStats.SupportingFragments += supportFragments;
        mStats.InitialSupportingFragments += mJunctionTracker.initialSupportingFrags();
    }

    private void processCandidateReadGroups(final List<ReadGroup> candidateGroups)
    {
        // write any candidate groups which were marked as linked to a junction group in another partition
        // otherwise write them to the candidate BAMs to be checked later on
        List<ReadGroup> matchedCandidateGroups = Lists.newArrayList();

        for(ReadGroup readGroup : candidateGroups)
        {
            if(readGroup.reads().stream().anyMatch(x -> x.readType() == ReadType.REMOTE_SUPPORT))
            {
                matchedCandidateGroups.add(readGroup);
                ++mStats.CandidateMatched;
            }
            else
            {
                mCandidateWriter.writeCandidateReads(readGroup);
            }
        }

        if(!matchedCandidateGroups.isEmpty())
            mWriter.writeReadGroups(matchedCandidateGroups);
    }

    private void perfCounterStart(final PerfCounters pc)
    {
        if(mConfig.PerfDebug)
            mPerfCounters.get(pc.ordinal()).start(mRegion.toString());
        else
            mPerfCounters.get(pc.ordinal()).start();
    }

    private void perfCounterStop(final PerfCounters pc) { mPerfCounters.get(pc.ordinal()).stop(); }
}
