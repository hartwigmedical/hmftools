package com.hartwig.hmftools.redux.methyl;

import static java.lang.Math.abs;
import static java.lang.Math.max;
import static java.lang.Math.min;
import static java.lang.String.format;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.INVALID_READ_INDEX;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.readToString;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_A_BYTE;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_C_BYTE;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_G_BYTE;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_T_BYTE;
import static com.hartwig.hmftools.common.redux.BaseQualAdjustment.minQual;
import static com.hartwig.hmftools.redux.ReduxConfig.RD_LOGGER;
import static com.hartwig.hmftools.redux.methyl.CpGSite.fragmentOrientation;
import static com.hartwig.hmftools.redux.methyl.MethylConstants.METHYL_UNCERTAIN;
import static com.hartwig.hmftools.redux.methyl.MethylUtils.calcMethylationLikelihood;
import static com.hartwig.hmftools.redux.methyl.MethylUtils.setMethylationTag;

import java.util.Collections;
import java.util.LinkedList;
import java.util.List;
import java.util.Queue;
import java.util.stream.Collectors;

import com.google.common.annotations.VisibleForTesting;
import com.google.common.collect.Lists;
import com.google.common.collect.Queues;
import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeInterface;
import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.redux.BaseQualAdjustment;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.redux.ReduxConfig;

import htsjdk.samtools.SAMRecord;

public class MethylRegionProcessor
{
    private final boolean mEnabled;
    private final RefGenomeInterface mRefGenome;
    private ChrBaseRegion mCurrentRegion;
    private final Queue<CpGSite> mSites;
    private final List<CpGSite> mCompletedSites;

    private final LinkedList<SAMRecord> mReads;
    private int mLowerReadPosition;
    private int mLastReadIndex;

    // stats
    private int mMaxCachedReads;
    private int mTotalSites;
    private int mMethylatedSites;
    private int mUncertainSites;
    private int mLastReadCacheSize;

    public MethylRegionProcessor(final RefGenomeInterface refGenome, boolean enabled)
    {
        mEnabled = enabled;
        mRefGenome = refGenome;
        mSites = Queues.newArrayDeque();
        mReads = new LinkedList<>();
        mCompletedSites = Lists.newArrayList();
        mCurrentRegion = null;
        mLowerReadPosition = 0;
        mLastReadIndex = -1;

        mMaxCachedReads = 0;
        mTotalSites = 0;
        mMethylatedSites = 0;
        mUncertainSites = 0;
        mLastReadCacheSize = 0;
    }

    public boolean enabled() { return mEnabled; }

    public void setupRegion(final ChrBaseRegion region)
    {
        if(!mEnabled)
            return;

        reset();
        mCurrentRegion = region;
        mLowerReadPosition = 0;

        mSites.addAll(MethylUtils.findSites(mCurrentRegion, mRefGenome));
        mTotalSites = mSites.size();
        RD_LOGGER.debug("region({}) found {} CpG methylation sites", mCurrentRegion, mSites.size());
    }

    public void reset()
    {
        mReads.clear();
        mSites.clear();
        mCompletedSites.clear();
        mCurrentRegion = null;
        mLowerReadPosition = 0;
        mLastReadIndex = -1;
        mLastReadCacheSize = 0;
    }

    private void logStats()
    {
        if(mCurrentRegion == null)
            return;

        RD_LOGGER.debug("region({}) sites({}) maxReadCached({}) methylated({}) uncertain({})",
                mCurrentRegion, mTotalSites, mMaxCachedReads, mMethylatedSites, mUncertainSites);
    }

    public List<SAMRecord> flushReads()
    {
        List<SAMRecord> purgeReads;

        if(!mReads.isEmpty())
        {
            int maxPosition = mReads.stream().mapToInt(x -> x.getAlignmentEnd()).max().orElse(0);

            List<CpGSite> sites = mSites.stream().filter(x -> x.position() <= maxPosition).collect(Collectors.toList());
            purgeReads = Lists.newArrayList(mReads);

            processCompletedSites(sites);
        }
        else
        {
            purgeReads = Collections.emptyList();
        }

        logStats();
        reset();

        return purgeReads;
    }

    public boolean readCoversSite(final SAMRecord read)
    {
        if(!mEnabled || mSites.isEmpty())
            return false;

        for(CpGSite site : mSites)
        {
            if(site.position() < read.getAlignmentStart())
                continue;

            return MethylUtils.readCoversSite(read, site);
        }

        return false;
    }

    public static boolean ignoreRead(final SAMRecord read)
    {
        return read.getReadUnmappedFlag() || read.getDuplicateReadFlag() || read.isSecondaryAlignment();
    }

    public boolean canSkipProcessing(final SAMRecord read)
    {
        if(ignoreRead(read))
            return true;

        // a read which covers no sites may still need to flush prior reads
        return !readCoversSite(read) && mReads.isEmpty();
    }

    public void processRead(final SAMRecord read)
    {
        int readStart = read.getAlignmentStart();

        if(readStart < mLowerReadPosition)
        {
            RD_LOGGER.warn("read({}) before lower bound position({})", readToString(read), mLowerReadPosition);
        }

        if(ReduxConfig.LogReadCacheVerbose && mCompletedSites.stream().anyMatch(x -> MethylUtils.readCoversSite(read, x)))
        {
            CpGSite earlierSite = mCompletedSites.stream().filter(x -> MethylUtils.readCoversSite(read, x)).findFirst().orElse(null);
            RD_LOGGER.warn("read({}) covers earlier site({})", readToString(read), earlierSite);
        }

        int readEnd = read.getAlignmentEnd();

        // manually inject the read into the reads list since cannot guarantee it has been received in order
        if(mReads.isEmpty())
        {
            mLastReadIndex = 0;
            mReads.add(read);
        }
        else
        {
            mLastReadIndex = min(mLastReadIndex, mReads.size() - 1);

            if(mReads.get(mLastReadIndex).getAlignmentStart() == read.getAlignmentStart())
            {
                ++mLastReadIndex;
                mReads.add(mLastReadIndex, read);
            }
            else if(mReads.get(mLastReadIndex).getAlignmentStart() < read.getAlignmentStart())
            {
                while(mLastReadIndex < mReads.size() && mReads.get(mLastReadIndex).getAlignmentStart() <= readStart)
                {
                    ++mLastReadIndex;
                }

                mReads.add(mLastReadIndex, read);
            }
            else
            {
                while(mLastReadIndex > 0 && mReads.get(mLastReadIndex).getAlignmentStart() > readStart)
                {
                    --mLastReadIndex;
                }

                if(mReads.get(mLastReadIndex).getAlignmentStart() < readStart)
                    ++mLastReadIndex;

                mReads.add(mLastReadIndex, read);
            }
        }

        if(ReduxConfig.LogReadCacheVerbose)
            checkReadOrdering();

        mMaxCachedReads = max(mMaxCachedReads, mReads.size());

        // apply read to relevant sites
        for(CpGSite site : mSites)
        {
            if(readStart > site.position()) // should have already been purged
                continue;

            if(readEnd < site.position())
                break;

            site.processRead(read);
        }
    }

    public List<SAMRecord> updateLowerReadPosition(final int lowerReadPosition)
    {
        mLowerReadPosition = lowerReadPosition;

        // check for reads which can be processed - those whose ends are now earlier than the current alignment start
        if(mReads.get(0).getAlignmentEnd() >= mLowerReadPosition)
            return Collections.emptyList();

        List<CpGSite> completedSites = Lists.newArrayList();

        while(!mSites.isEmpty())
        {
            if(mSites.peek().position() < mLowerReadPosition)
            {
                completedSites.add(mSites.remove());
            }
            else
            {
                break;
            }
        }

        processCompletedSites(completedSites);
        mCompletedSites.addAll(completedSites);

        int index = 0;
        while(index < mReads.size() && mReads.get(index).getAlignmentEnd() < mLowerReadPosition)
        {
            ++index;
        }

        int purgedReadCount = index;
        List<SAMRecord> purgeReads = Lists.newArrayListWithCapacity(purgedReadCount);

        for(int i = 0; i < purgedReadCount; ++i)
        {
            purgeReads.add(mReads.remove(0));
        }


        // TODO: move logging to trace or remove
        /*
        RD_LOGGER.debug("region({}) currentStart({}) purgedReads({} range={}->{}) cachedReads({} range={}->{})",
                mCurrentRegion, purgeReads.size(), mCurrentAlignmentStart,
                purgeReads.stream().mapToInt(x -> x.getAlignmentStart()).min().orElse(0),
                purgeReads.stream().mapToInt(x -> x.getAlignmentEnd()).max().orElse(0),
                mReads.size(),
                mReads.stream().mapToInt(x -> x.getAlignmentStart()).min().orElse(0),
                mReads.stream().mapToInt(x -> x.getAlignmentEnd()).max().orElse(0));
        */

        logReadCache();
        return purgeReads;
    }

    private void processCompletedSites(final List<CpGSite> completedSites)
    {
        // update bases and quals from methylation sites
        for(CpGSite site : completedSites)
        {
            double methylationRate = calcMethylationLikelihood(site);

            RD_LOGGER.debug("site({}) processed with methylRate({})", site, format("%.2f", methylationRate));

            if(methylationRate == METHYL_UNCERTAIN)
                ++mUncertainSites;
            else if(methylationRate > 0)
                ++mMethylatedSites;

            for(SAMRecord read : mReads)
            {
                if(read.getAlignmentStart() > site.position())
                    break;

                if(MethylUtils.readCoversSite(read, site))
                {
                    setReadMethylationData(read, site, methylationRate);
                }
            }
        }
    }

    protected static void setReadMethylationData(final SAMRecord read, final CpGSite site, double methylationRate)
    {
        if(methylationRate == 0)
            return;

        int readIndex = CigarUtils.getReadIndexFromPosition(read.getAlignmentStart(), read.getCigar().getCigarElements(), site.position());

        if(readIndex == INVALID_READ_INDEX || readIndex >= read.getReadBases().length - 1)
            return;

        byte cBase = read.getReadBases()[readIndex];
        byte gBase = read.getReadBases()[readIndex + 1];

        Orientation fragmentOrientation = fragmentOrientation(read);

        int updatedReadBase = -1;

        if(fragmentOrientation == Orientation.FORWARD)
        {
            if(cBase == DNA_T_BYTE && gBase == DNA_G_BYTE)
            {
                if(methylationRate > 0)
                    updatedReadBase = readIndex;
            }
            else if(methylationRate == METHYL_UNCERTAIN)
            {
                updatedReadBase = readIndex;
            }
        }
        else
        {
            if(cBase == DNA_C_BYTE && gBase == DNA_A_BYTE)
            {
                if(methylationRate > 0)
                    updatedReadBase = readIndex + 1;
            }
            else if(methylationRate == METHYL_UNCERTAIN)
            {
                updatedReadBase = readIndex + 1;
            }
        }

        if(updatedReadBase >= 0)
        {
            if(methylationRate > 0)
            {
                byte refBase = updatedReadBase == readIndex ? DNA_C_BYTE : DNA_G_BYTE;
                byte[] readBases = read.getReadBases();
                readBases[updatedReadBase] = refBase;
                read.setReadBases(readBases);
            }
            else if(methylationRate == METHYL_UNCERTAIN)
            {
                byte baseQual = read.getBaseQualities()[updatedReadBase];
                byte[] baseQuals = read.getBaseQualities();
                baseQuals[updatedReadBase] = minQual(baseQual, BaseQualAdjustment.BASE_QUAL_MINIMUM);
                read.setBaseQualities(baseQuals);
            }
        }

        /*
        if(site.position() == 10001170)
        {
            RD_LOGGER.debug("site({}) read({}) methylRate({}) updateIndex({})",
                    site, readToString(read), format("%.2f", methylationRate), updatedReadBase);
        }
        */

        setMethylationTag(read, readIndex, methylationRate);
    }

    private static final int LOG_READ_DIFF = 100; // TODO: bump to 500-1K

    private void logReadCache()
    {
        int newSize = mReads.size();

        if(abs(newSize - mLastReadCacheSize) >= LOG_READ_DIFF)
        {
            RD_LOGGER.debug("region({}) methylation read cache({} -> {})", mCurrentRegion, mLastReadCacheSize, newSize);
            mLastReadCacheSize = newSize;
        }
    }

    private void checkReadOrdering()
    {
        for(int i = 0; i < mReads.size() - 1; ++i)
        {
            if(mReads.get(i).getAlignmentStart() > mReads.get(i + 1).getAlignmentStart())
            {
                RD_LOGGER.debug("methyl cached reads out of order:");
                RD_LOGGER.debug("{}: {}", i, readToString(mReads.get(i)));
                RD_LOGGER.debug("{}: {}", i + 1, readToString(mReads.get(i + 1)));
                return;
            }
        }
    }

    public String toString()
    {
        return format("region(%s) sites(%d) reads(%d) lowerPositionBound(%d)",
                mCurrentRegion, mSites.size(), mReads.size(), mLowerReadPosition);
    }

    @VisibleForTesting
    public int cachedReadCount() { return mReads.size(); }

    @VisibleForTesting
    public List<CpGSite> sites() { return mSites.stream().collect(Collectors.toList()); }
}
