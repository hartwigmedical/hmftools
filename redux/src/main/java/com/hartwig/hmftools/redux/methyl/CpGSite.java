package com.hartwig.hmftools.redux.methyl;

import static java.lang.Math.min;
import static java.lang.String.format;

import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_A_BYTE;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_C_BYTE;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_G_BYTE;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_T_BYTE;
import static com.hartwig.hmftools.redux.ReduxConfig.RD_LOGGER;
import static com.hartwig.hmftools.redux.methyl.MethylConstants.METHYL_BASE_QUAL_THRESHOLD;

import java.util.List;

import com.google.common.annotations.VisibleForTesting;
import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.region.Orientation;

import htsjdk.samtools.SAMRecord;

public class CpGSite
{
    private final String mChromosome;
    private final int mPosition;

    private int mLowBaseQual;
    private int mTotalForwardCount;
    private int mTotalReverseCount;
    private int mRefForwardCount;
    private int mRefReverseCount;
    private final MutationData mCtoTForward;
    private final MutationData mGtoAReverse;

    private final List<MutationData> mAllCombinations;

    protected static final String MUT_C_TO_T = "C>T";
    protected static final String MUT_G_TO_A = "G>A";

    public CpGSite(final String chromosome, final int position)
    {
        mChromosome = chromosome;
        mPosition = position;

        mLowBaseQual = 0;
        mTotalForwardCount = 0;
        mTotalReverseCount = 0;
        mRefForwardCount = 0;
        mRefReverseCount = 0;

        mAllCombinations = Lists.newArrayList();

        mCtoTForward = new MutationData(MUT_C_TO_T, Orientation.FORWARD);
        mGtoAReverse = new MutationData(MUT_G_TO_A, Orientation.REVERSE);
    }

    public String chromosome() { return mChromosome; }
    public int position() { return mPosition; }
    public int endPosition() { return mPosition + 1; }

    public int lowBaseQual() { return mLowBaseQual; }
    public int totalForwardCount() { return mTotalForwardCount; }
    public int totalReverseCount() { return mTotalReverseCount; }
    public int refForwardCount() { return mRefForwardCount; }
    public int refReverseCount() { return mRefReverseCount; }

    public MutationData mutationCtoT() { return mCtoTForward; }
    public MutationData mutationGtoA() { return mGtoAReverse; }
    public List<MutationData> otherMutations() { return mAllCombinations; }

    public MutationData mutationCtoNonT()
    {
        return mAllCombinations.stream().filter(x -> x.Orient.isForward() && x.Alt.endsWith("G")).findFirst().orElse(null);
    }

    public MutationData mutationGtoNonA()
    {
        return mAllCombinations.stream().filter(x -> x.Orient.isReverse() && x.Alt.startsWith("C")).findFirst().orElse(null);
    }

    public void processRead(final SAMRecord read)
    {
        int readIndex = CigarUtils.getReadIndexFromPosition(read.getAlignmentStart(), read.getCigar().getCigarElements(), mPosition);

        if(readIndex < 0 || readIndex >= read.getReadBases().length - 1)
            return;

        Orientation fragmentOrientation = fragmentOrientation(read);

        if(fragmentOrientation.isForward())
            ++mTotalForwardCount;
        else
            ++mTotalReverseCount;

        byte cBase = read.getReadBases()[readIndex];
        byte gBase = read.getReadBases()[readIndex + 1];

        byte cQual = read.getBaseQualities()[readIndex];
        byte gQual = read.getBaseQualities()[readIndex + 1];

        if(min(cQual, gQual) < METHYL_BASE_QUAL_THRESHOLD)
        {
            ++mLowBaseQual;
            return;
        }

        boolean cIsRef = cBase == DNA_C_BYTE;
        boolean cIsMeth = cBase == DNA_T_BYTE; // a candidate

        boolean gIsRef = gBase == DNA_G_BYTE;
        boolean gIsMeth = gBase == DNA_A_BYTE;

        if(cIsRef && gIsRef)
        {
            if(fragmentOrientation.isForward())
                ++mRefForwardCount;
            else
                ++mRefReverseCount;

            return;
        }

        byte cBaseQual = read.getBaseQualities()[readIndex];
        byte gBaseQual = read.getBaseQualities()[readIndex + 1];

        byte mutationQual;

        if(!cIsRef && !gIsRef)
        {
            mutationQual = (byte) ((cBaseQual + gBaseQual) / 2);
        }
        else
        {
            mutationQual = !cIsRef ? cBaseQual : gBaseQual;
        }

        /*
        if(record.getReadNegativeStrandFlag() == record.getMateNegativeStrandFlag())
        {
            addAnyMutationCount(cBase, gBase, null, mutationQual);
        }
        */

        if(RD_LOGGER.isTraceEnabled())
        {
            boolean standardMeth = fragmentOrientation == Orientation.FORWARD ? (cIsMeth && gIsRef) : (gIsMeth && cIsRef);

            RD_LOGGER.trace("site({}:{}) read({}) {} fragOrient({}) bases({}-{}) quals({}-{}) cStatus({}) gStatus({})",
                    mChromosome, mPosition, read.getReadName(), standardMeth ? "STD_METH" : "OTHER", fragmentOrientation,
                    cBase, gBase, cBaseQual, gBaseQual, cIsRef ? "ref" : (cIsMeth ? "meth" : "alt"), gIsRef ? "ref" : (gIsMeth ? "meth" : "alt"));
        }

        if(fragmentOrientation == Orientation.FORWARD)
        {
            if(cIsMeth && gIsRef)
            {
                mCtoTForward.addCount(cBaseQual);
                return;
            }
        }
        else
        {
            if(gIsMeth && cIsRef)
            {
                mGtoAReverse.addCount(gBaseQual);
                return;
            }
        }

        addAnyMutationCount(cBase, gBase, fragmentOrientation, mutationQual);
    }

    private void addAnyMutationCount(byte cBase, byte gBase, final Orientation fragmentOrientation, byte mutationQual)
    {
        String alt = format("%c%c", cBase, gBase);

        MutationData mutation = mAllCombinations.stream()
                .filter(x -> x.Alt.equals(alt) && x.Orient == fragmentOrientation)
                .findFirst().orElse(null);

        if(mutation == null)
        {
            mutation = new MutationData(alt, fragmentOrientation);
            mAllCombinations.add(mutation);
        }

        mutation.addCount(mutationQual);
    }

    protected static Orientation fragmentOrientation(final SAMRecord read)
    {
        if(read.getFirstOfPairFlag())
        {
            return !read.getReadNegativeStrandFlag() ? Orientation.FORWARD : Orientation.REVERSE;
        }
        else
        {
            return read.getReadNegativeStrandFlag() ? Orientation.FORWARD : Orientation.REVERSE;
        }
    }

    public String toString()
    {
        return format("%s:%d depth(%d ref=%d) C>T(%d) G>A(%d) other(%d)",
                mChromosome, mPosition, mTotalForwardCount + mTotalReverseCount, mRefForwardCount + mRefReverseCount,
                mCtoTForward.Count, mGtoAReverse.Count, mAllCombinations.stream().mapToInt(x -> x.Count).sum());
    }

    @VisibleForTesting
    public void addValues(int totalFwdCount, int totalRevCount, int refFwdCount, int refRevCount, int cToTCount, int gToACount, byte qual)
    {
        mTotalForwardCount += totalFwdCount;
        mTotalReverseCount += totalRevCount;
        mRefForwardCount += refFwdCount;
        mRefReverseCount += refRevCount;
        mCtoTForward.Count += cToTCount;
        mCtoTForward.TotalBaseQual += cToTCount * qual;
        mGtoAReverse.Count += gToACount;
        mGtoAReverse.TotalBaseQual += gToACount * qual;
    }

    @VisibleForTesting
    public void reset()
    {
        mTotalForwardCount = 0;
        mTotalReverseCount = 0;
        mRefForwardCount = 0;
        mRefReverseCount = 0;
        mCtoTForward.Count = 0;
        mCtoTForward.TotalBaseQual = 0;
        mGtoAReverse.Count = 0;
        mGtoAReverse.TotalBaseQual = 0;
        mAllCombinations.clear();
    }
}
