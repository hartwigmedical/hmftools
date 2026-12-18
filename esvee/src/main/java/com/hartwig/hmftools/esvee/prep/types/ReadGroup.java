package com.hartwig.hmftools.esvee.prep.types;

import static java.lang.String.format;

import static com.hartwig.hmftools.common.utils.file.FileDelimiters.ITEM_DELIM;
import static com.hartwig.hmftools.esvee.prep.SpanningReadCache.formChromosomePartition;
import static com.hartwig.hmftools.esvee.prep.types.ReadFilterType.SOFT_CLIP_LOW_BASE_QUAL;
import static com.hartwig.hmftools.esvee.prep.types.ReadType.CANDIDATE_SUPPORT;
import static com.hartwig.hmftools.esvee.prep.types.ReadType.NO_SUPPORT;
import static com.hartwig.hmftools.esvee.prep.types.ReadType.SUPPORT;

import java.util.Comparator;
import java.util.List;
import java.util.Set;
import java.util.StringJoiner;

import javax.annotation.Nullable;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.genome.chromosome.HumanChromosome;
import com.hartwig.hmftools.common.bam.SupplementaryReadData;
import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.esvee.prep.ReadInfo;

import htsjdk.samtools.SAMRecord;

public class ReadGroup
{
    private final String mReadId;
    private final List<PrepRead> mReads;

    private ReadGroupStatus mStatus;
    private List<JunctionPosition> mJunctionPositions;

    private List<ReadInfo> mReadInfos;

    private class JunctionPosition
    {
        public final int Position;
        public final Orientation Orient;

        public JunctionPosition(final int position, final Orientation orientation)
        {
            Position = position;
            Orient = orientation;
        }
    }

    public ReadGroup(final PrepRead read, @Nullable final String readId)
    {
        mReadId = readId;
        mReads = Lists.newArrayListWithCapacity(2);
        mStatus = ReadGroupStatus.UNSET;
        mJunctionPositions = null;

        mReadInfos = null;

        addRead(read);
    }

    public ReadGroup(final PrepRead read)
    {
        this(read, null);
    }

    public final String id() { return mReadId != null ? mReadId : mReads.get(0).id(); }
    public List<PrepRead> reads() { return mReads; }
    public int size() { return mReads.size(); }

    public String junctionPositionsStr()
    {
        if(mJunctionPositions == null || mJunctionPositions.isEmpty())
            return "";

        StringJoiner sj = new StringJoiner(ITEM_DELIM);
        mJunctionPositions.forEach(x -> sj.add(format("%d:%d", x.Position, x.Orient.asByte())));
        return sj.toString();
    }

    public void addRead(final PrepRead read)
    {
        mReads.add(read);
        addReadInfo(read);
    }

    public boolean hasJunctionPosition(final JunctionData junctionData)
    {
        return mJunctionPositions != null
                && mJunctionPositions.stream().anyMatch(x -> x.Position == junctionData.Position && x.Orient == junctionData.Orient);
    }

    public boolean hasJunctionPositions() { return mJunctionPositions != null && !mJunctionPositions.isEmpty(); }

    public void addJunctionPosition(final JunctionData junctionData)
    {
        if(mJunctionPositions == null)
            mJunctionPositions = Lists.newArrayList();

        if(!hasJunctionPosition(junctionData))
            mJunctionPositions.add(new JunctionPosition(junctionData.Position, junctionData.Orient));
    }

    public void clearJunctionPositions()
    {
        if(mJunctionPositions != null)
            mJunctionPositions.clear();
    }

    public ReadGroupStatus groupStatus() { return mStatus; }

    public boolean isSimpleComplete()
    {
        // no supplementaries and both reads received or no mate
        if(mReads.size() == 1)
        {
            PrepRead read = mReads.get(0);
            return !read.hasMate() && !read.hasSuppAlignment();
        }

        return mReads.size() == 2 && mReads.stream().allMatch(x -> !x.hasSuppAlignment() && !x.isSupplementaryAlignment());
    }

    public boolean allNoSupport() { return mReads.stream().allMatch(x -> x.readType() == NO_SUPPORT); }

    public boolean hasReadType(final ReadType type) { return mReads.stream().anyMatch(x -> x.readType() == type); }

    public void setGroupState(final ReadGroupStatus status) { mStatus = status; }

    public List<ReadInfo> deriveReadInfo()
    {
        if(mReadInfos != null)
            return mReadInfos;

        mReadInfos = Lists.newArrayListWithCapacity(3);
        mReads.forEach(x -> addReadInfo(x));
        return mReadInfos;
    }

    private void addReadInfo(final PrepRead read)
    {
        if(mReadInfos == null)
        {
            mReadInfos = Lists.newArrayListWithCapacity(3);
        }

        ReadInfo existing = mReadInfos.stream().filter(x -> x.matches(read.record())).findFirst().orElse(null);

        if(existing != null)
        {
            existing.Received = true;
        }
        else
        {
            mReadInfos.add(new ReadInfo(read.record()));
        }

        // then their mates and supplementary data
        if(read.isUnmapped())
            return;

        boolean isSupplementary = read.isSupplementaryAlignment();
        boolean isFirstInPair = read.isFirstOfPair();

        if(read.hasSuppAlignment())
        {
            // could handle multiple supplementaries but for now keep logic as-is
            SupplementaryReadData suppData = read.supplementaryAlignment();
            addLinkedReadInfo(suppData.Chromosome, suppData.Position, isFirstInPair, !isSupplementary);
        }

        if(read.hasMate() && HumanChromosome.contains(read.MateChromosome))
        {
            addLinkedReadInfo(read.MateChromosome, read.MatePosStart, !isFirstInPair, false);
        }
    }

    private void addLinkedReadInfo(final String chromosome, final int posStart, final boolean firstInPair, final boolean supplementary)
    {
        ReadInfo readInfo = new ReadInfo(chromosome, posStart, firstInPair, supplementary);

        if(mReadInfos.stream().noneMatch(x -> x.matches(readInfo)))
            mReadInfos.add(new ReadInfo(chromosome, posStart, firstInPair, supplementary));
    }

    public boolean isComplete() { return deriveReadInfo().stream().allMatch(x -> x.Received); }
    public int pendingReadCount() { return (int)deriveReadInfo().stream().filter(x -> !x.Received).count(); }

    public String toString()
    {
        return format("reads(%d) initRead(%s:%d-%d) id(%s) pending(%d)",
                mReads.size(), mReads.get(0).Chromosome, mReads.get(0).AlignmentStart, mReads.get(0).AlignmentEnd, id(), pendingReadCount());
    }

    public static void addUniqueReadGroups(final Set<String> readIds, final List<ReadGroup> uniqueGroups, final List<ReadGroup> readGroups)
    {
        for(ReadGroup readGroup : readGroups)
        {
            if(readIds.contains(readGroup.id()))
                continue;

            readIds.add(readGroup.id());
            uniqueGroups.add(readGroup);
        }
    }

    public static class ReadGroupComparator implements Comparator<ReadGroup>
    {
        public int compare(final ReadGroup first, final ReadGroup second)
        {
            return first.reads().get(0).AlignmentStart - second.reads().get(0).AlignmentStart;
        }
    }


    @Deprecated
    public boolean conditionalOnRemoteReads()
    {
        // a candidate or supporting SC low-qual read needs to check that its remote mate read supports a junction
        // an exception is where a supplementary supporting a junction is paired with a non-supp candidate
        if(mReads.stream().allMatch(x -> x.readType() == CANDIDATE_SUPPORT
                || x.readType() == NO_SUPPORT
                || x.isUnmapped()
                || (x.readType() == SUPPORT && ReadFilterType.isSet(x.filters(), SOFT_CLIP_LOW_BASE_QUAL))))
        {
            return true;
        }

        return false;
    }

    @Deprecated
    public void setPartitionCount(final ChrBaseRegion region, int partitionSize)
    {
        /*
        for(PrepRead read : mReads)
        {
            if(read.isUnmapped())
                continue;

            if(read.hasSuppAlignment())
            {
                SupplementaryReadData suppData = read.supplementaryAlignment();

                if(!supplementaryInRegion(suppData, region))
                {
                    mRemotePartitions.add(formChromosomePartition(suppData.Chromosome, suppData.Position, partitionSize));
                }
            }

            if(read.hasMate() && HumanChromosome.contains(read.MateChromosome) && !region.containsPosition(read.MateChromosome, read.MatePosStart))
            {
                mRemotePartitions.add(formChromosomePartition(read.MateChromosome, read.MatePosStart, partitionSize));
            }
        }
        */
    }

    @Deprecated
    private static boolean supplementaryInRegion(final SupplementaryReadData suppData, final ChrBaseRegion region)
    {
        return suppData != null && region.containsPosition(suppData.Chromosome, suppData.Position);
    }
}
