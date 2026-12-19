package com.hartwig.hmftools.esvee.prep;

import static com.hartwig.hmftools.esvee.assembly.AssemblyConfig.SV_LOGGER;
import static com.hartwig.hmftools.esvee.common.WriteType.CACHE_BAM;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.List;
import java.util.Map;
import java.util.concurrent.Callable;
import java.util.stream.Collectors;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.bamops.BamMerger;
import com.hartwig.hmftools.common.perf.TaskExecutor;
import com.hartwig.hmftools.esvee.prep.types.PrepRead;
import com.hartwig.hmftools.esvee.prep.types.ReadGroup;
import com.hartwig.hmftools.esvee.prep.types.ReadType;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMRecordIterator;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;

public class CandidateBamCache
{
    private final PrepConfig mConfig;

    private final List<CandidateBam> mCandidateBamWriters;

    public CandidateBamCache(final PrepConfig config)
    {
        mConfig = config;
        mCandidateBamWriters = Lists.newArrayList();
    }

    public List<CandidateBam> getCandidateWriters(int taskCount)
    {
        if(mCandidateBamWriters.isEmpty())
        {
            for(int i = 0; i < taskCount; ++i)
            {
                String bamFile = String.format("%s_%d.bam", mConfig.formFilename(CACHE_BAM), i);

                SAMFileHeader fileHeader = BamMerger.buildCombinedHeader(mConfig.BamFiles, mConfig.RefGenomeFile);

                fileHeader.setSortOrder(SAMFileHeader.SortOrder.unsorted);

                SAMFileWriter writer = new SAMFileWriterFactory().makeBAMWriter(fileHeader, false, new File(bamFile));

                CandidateBam candidateBam = new CandidateBam(bamFile, writer);
                mCandidateBamWriters.add(candidateBam);
            }
        }

        return mCandidateBamWriters;
    }

    public void assignCandidateReads(final ResultsWriter resultsWriter, final Map<String,CachedReadGroup> readGroups)
    {
        if(mCandidateBamWriters.isEmpty())
            return;

        int totalCached = mCandidateBamWriters.stream().mapToInt(x -> x.writtenCount()).sum();

        SV_LOGGER.info("assigning {} candidate reads to {} junctionFrags", totalCached, readGroups.size());

        // close before re-accessing
        mCandidateBamWriters.forEach(x -> x.close());

        List<CandidateReadMatchTask> candidateBamReaders = Lists.newArrayList();

        for(int i = 0; i < mCandidateBamWriters.size(); ++i)
        {
            CandidateBam candidateBam = mCandidateBamWriters.get(i);

            SamReader samReader = SamReaderFactory.makeDefault()
                    .referenceSequence(new File(mConfig.RefGenomeFile))
                    .open(new File(candidateBam.bamFile()));

            CandidateReadMatchTask task = new CandidateReadMatchTask(i, samReader, resultsWriter, readGroups);
            candidateBamReaders.add(task);
        }

        List<Callable<Void>> callableList = candidateBamReaders.stream().collect(Collectors.toList());

        if(!TaskExecutor.executeTasks(callableList, mConfig.Threads))
            System.exit(1);

        int totalMatchedReads = candidateBamReaders.stream().mapToInt(x -> x.matchedReads()).sum();
        int completeGroups = (int)readGroups.values().stream().filter(x -> x.isComplete()).count();

        SV_LOGGER.info("candidate reads assignment complete, total matched reads({}) complete read groups({})",
                totalMatchedReads, completeGroups);

        // clean-up cache files
        if(!mConfig.NoCleanUp)
        {
            try
            {
                SV_LOGGER.debug("deleting {} candidate BAMs", mCandidateBamWriters.size());

                for(CandidateBam candidateBam : mCandidateBamWriters)
                {
                    Files.delete(Paths.get(candidateBam.bamFile()));
                }
            }
            catch(IOException e)
            {
                SV_LOGGER.error("failed to delete candidate BAM: {}", e.toString());
            }
        }
    }

    private class CandidateReadMatchTask implements Callable<Void>
    {
        private final int mInstance;
        private final SamReader mSamReader;
        private final ResultsWriter mResultsWriter;
        private final Map<String,CachedReadGroup> mReadGroups;
        private int mMatchedReads;

        public CandidateReadMatchTask(
                int instance, final SamReader samReader, final ResultsWriter resultsWriter, final Map<String,CachedReadGroup> readGroups)
        {
            mInstance = instance;
            mSamReader = samReader;
            mResultsWriter = resultsWriter;
            mReadGroups = readGroups;
            mMatchedReads = 0;
        }

        private static final int READ_GROUP_FLUSH = 1000;

        public int matchedReads() { return mMatchedReads; }

        @Override
        public Void call()
        {
            int recordCount = 0;

            SAMRecordIterator iter = mSamReader.iterator();

            List<ReadGroup> readGroups = Lists.newArrayList();

            while(iter.hasNext())
            {
                SAMRecord record = iter.next();
                ++recordCount;

                CachedReadGroup cachedReadGroup = mReadGroups.get(record.getReadName());

                if(cachedReadGroup == null)
                    continue;

                if(cachedReadGroup.hasReceivedRead(record))
                    continue;

                cachedReadGroup.addReadInfo(record);

                if(cachedReadGroup.isComplete())
                {
                    SV_LOGGER.trace("readGroup({}) now complete", cachedReadGroup);
                }

                ++mMatchedReads;

                PrepRead read = PrepRead.from(record);
                read.setReadType(ReadType.REMOTE_SUPPORT);
                ReadGroup readGroup = new ReadGroup(read);
                readGroups.add(readGroup);

                if(readGroups.size() >= READ_GROUP_FLUSH)
                {
                    mResultsWriter.writeReadGroups(readGroups);
                    readGroups.clear();
                }

                if((recordCount % 100000) == 0)
                {
                    SV_LOGGER.debug("{}: processed {} candidate reads, matched({})", mInstance, recordCount, mMatchedReads);
                }
            }

            mResultsWriter.writeReadGroups(readGroups);

            SV_LOGGER.debug("{}: matched and wrote {} candidate reads", mInstance, mMatchedReads);

            return null;
        }
    }
}
