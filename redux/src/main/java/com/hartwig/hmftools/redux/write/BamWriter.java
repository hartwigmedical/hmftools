package com.hartwig.hmftools.redux.write;

import static java.lang.String.format;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.UMI_ATTRIBUTE;
import static com.hartwig.hmftools.redux.ReduxConstants.BQR_MIN_MAP_QUAL;
import static com.hartwig.hmftools.redux.common.FragmentStatus.DUPLICATE;
import static com.hartwig.hmftools.redux.common.FragmentStatus.PRIMARY;

import java.util.List;
import java.util.concurrent.atomic.AtomicLong;

import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.redux.bqr.BaseQualRecalibration;
import com.hartwig.hmftools.redux.bqr.BqrRegionReader;
import com.hartwig.hmftools.redux.jitter.MsJitterAnalyser;
import com.hartwig.hmftools.common.utils.file.FileWriterUtils;
import com.hartwig.hmftools.redux.ReduxConfig;
import com.hartwig.hmftools.redux.duplicate.DuplicateGroup;
import com.hartwig.hmftools.redux.common.FragmentStatus;
import com.hartwig.hmftools.redux.common.ReadInfo;
import com.hartwig.hmftools.redux.methyl.MethylRegionProcessor;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMRecord;

public abstract class BamWriter
{
    protected final ReduxConfig mConfig;
    protected final String mFilename;
    protected final SAMFileWriter mSamFileWriter;
    protected final ReadDataWriter mReadDataWriter;

    private final MsJitterAnalyser mMsJitterAnalyser;
    private final BqrRegionReader mBqrProcessor;
    private final MethylRegionProcessor mMethylation;

    protected final AtomicLong mNonConsensusReadCount;
    protected final AtomicLong mConsensusReadCount;

    public BamWriter(
            final String filename, final ReduxConfig config, final ReadDataWriter readDataWriter, final SAMFileWriter samFileWriter,
            @Nullable final MsJitterAnalyser msJitterAnalyser, final BaseQualRecalibration bqr)
    {
        mFilename = filename;
        mConfig = config;
        mSamFileWriter = samFileWriter;
        mReadDataWriter = readDataWriter;
        mMsJitterAnalyser = msJitterAnalyser;
        mBqrProcessor = new BqrRegionReader(config.RefGenome, bqr.results(), bqr.regions());
        mMethylation = new MethylRegionProcessor(config.RefGenome, config.RunMethylation);

        mNonConsensusReadCount = new AtomicLong(0);
        mConsensusReadCount = new AtomicLong(0);
    }

    public String filename() { return mFilename; }

    public long nonConsensusWriteCount() { return mNonConsensusReadCount.get(); }
    public long consensusWriteCount() { return mConsensusReadCount.get(); }

    public long totalWriteCount() { return nonConsensusWriteCount() + consensusWriteCount(); }

    public abstract boolean isSorted();

    public void initialiseRegion(final ChrBaseRegion region)
    {
        // initialise BQR tracking
        mBqrProcessor.initialise(region);

        mMethylation.setupRegion(region);

        onRegionInitialised(region.Chromosome, region.start());
    }

    public void regionComplete()
    {
        // flush BQR results
        mBqrProcessor.onRegionComplete();

        if(mMethylation.enabled())
        {
            List<SAMRecord> purgedReads = mMethylation.flushReads();
            purgedReads.forEach(x -> captureReadInfo(x));
            purgedReads.forEach(x -> writeRecord(x));
        }

        onRegionComplete();
    }

    // methods to guide the sorted BAM writer
    public abstract void onRegionInitialised(final String chromosome, int startPosition);
    public abstract void onSetBoundaryPosition(int position, boolean isLower);
    public abstract void onRegionComplete();

    public void setBoundaryPosition(int position, boolean isLower)
    {
        if(!isLower || !mMethylation.enabled())
        {
            onSetBoundaryPosition(position, isLower);
            return;
        }

        // BQR and jitter must run after any methylation adjustments
        List<SAMRecord> purgedReads = mMethylation.updateLowerReadPosition(position);

        if(purgedReads.isEmpty())
            return;

        onSetBoundaryPosition(purgedReads.get(0).getAlignmentStart(), true);

        for(SAMRecord purgedRead : purgedReads)
        {
            captureReadInfo(purgedRead);
            writeRecord(purgedRead);
        }
    }

    // the public write methods are all thread-safe, using atomic counters and then the key SAM-write methods are handled
    // in the derived sync and non-sync implementations
    public void writeNonDuplicateReads(final List<ReadInfo> readInfos)
    {
        for(ReadInfo readInfo : readInfos)
        {
            // UMIs are not captured nor written for non-duplicates
            writeRead(readInfo.read(), FragmentStatus.NONE, readInfo.fragCoordinates().Key, "");
        }
    }

    public void writeNonDuplicateRead(final SAMRecord read)
    {
        writeRead(read, FragmentStatus.UNSET, "", "");
    }

    public void writeDuplicateGroup(final DuplicateGroup group)
    {
        String fragCoords = group.fragCoordinates().Key;
        if(group.consensusRead() != null)
        {
            SAMRecord read = group.consensusRead();
            processRecord(read);
            mConsensusReadCount.incrementAndGet();

            if(mReadDataWriter != null && mReadDataWriter.enabled())
                mReadDataWriter.writeReadData(read, PRIMARY, fragCoords, group.umi());
        }

        for(SAMRecord read : group.allReads())
        {
            if(mConfig.UMIs.Enabled)
                read.setAttribute(UMI_ATTRIBUTE, group.umi());

            // if the group was formed from unmapped poly-G reads then mark all reads as duplicates
            FragmentStatus fragmentStatus = !group.polyGUnmapped() && group.isPrimaryRead(read) ? PRIMARY : DUPLICATE;

            writeRead(read, fragmentStatus, fragCoords, group.umi());
        }
    }

    protected abstract void writeRecord(final SAMRecord read);
    public abstract long unsortedWriteCount();

    protected final void processRecord(final SAMRecord read)
    {
        if(!mMethylation.enabled() || mMethylation.canSkipProcessing(read))
        {
            captureReadInfo(read);

            if(mMethylation.enabled())
                onSetBoundaryPosition(read.getAlignmentStart(), false);

            writeRecord(read);
            return;
        }

        mMethylation.processRead(read);
    }

    public void captureReadInfo(final SAMRecord read)
    {
        if(read.getReadUnmappedFlag() || read.getDuplicateReadFlag() || read.getSupplementaryAlignmentFlag() || read.isSecondaryAlignment())
            return;

        if(read.getMappingQuality() < BQR_MIN_MAP_QUAL)
            return;

        if(mMsJitterAnalyser != null)
            mMsJitterAnalyser.processRead(read);

        if(mBqrProcessor.isActive())
            mBqrProcessor.processRecord(read);
    }

    public abstract void close();

    private void writeRead(
            final SAMRecord read, final FragmentStatus fragmentStatus, final String fragmentCoordinates, String umiId)
    {
        mNonConsensusReadCount.incrementAndGet();

        if(mReadDataWriter.enabled())
            mReadDataWriter.writeReadData(read, fragmentStatus, fragmentCoordinates, umiId);

        if(fragmentStatus == DUPLICATE)
        {
            if(mConfig.DropDuplicates)
                return;

            read.setDuplicateReadFlag(true); // overwrite any existing status
        }

        processRecord(read);
    }

    public String toString()
    {
        return format("file(%s)", FileWriterUtils.filenamePart(mFilename));
    }
}
