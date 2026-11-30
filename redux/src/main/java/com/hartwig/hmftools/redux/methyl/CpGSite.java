package com.hartwig.hmftools.redux.methyl;

import static java.lang.String.format;

import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_A_BYTE;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_C_BYTE;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_G_BYTE;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_T_BYTE;
import static com.hartwig.hmftools.redux.ReduxConfig.RD_LOGGER;

import java.util.List;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.region.Orientation;

import htsjdk.samtools.SAMRecord;

public class CpGSite
{
    private final String mChromosome;
    private final int mPosition;

    private int mTotalReads;
    private int mRefCount;
    private final MutationData mCtoTForward;
    private final MutationData mOtherForward;
    private final MutationData mGtoAReverse;
    private final MutationData mOtherReverse;

    private final List<MutationData> mAllCombinations;


    protected static final String MUT_C_TO_T = "C>T";
    protected static final String MUT_C_TO_NON_T = "C>nonT";
    protected static final String MUT_G_TO_A = "G>A";
    protected static final String MUT_G_TO_NON_A = "G>nonA";

    protected static final List<String> MUTATION_TYPES = List.of(MUT_C_TO_T, MUT_C_TO_NON_T, MUT_G_TO_A, MUT_G_TO_NON_A);

    public CpGSite(final String chromosome, final int position)
    {
        mChromosome = chromosome;
        mPosition = position;
        mRefCount = 0;
        mTotalReads = 0;

        mAllCombinations = Lists.newArrayList();

        mCtoTForward = new MutationData(MUT_C_TO_T, Orientation.FORWARD);
        mOtherForward = new MutationData(MUT_C_TO_NON_T, Orientation.FORWARD);
        mGtoAReverse = new MutationData(MUT_G_TO_A, Orientation.REVERSE);
        mOtherReverse = new MutationData(MUT_G_TO_NON_A, Orientation.REVERSE);
    }

    public String chromosome() { return mChromosome; }
    public int position() { return mPosition; }

    public int totalReads() { return mTotalReads; }
    public int refCount() { return mRefCount; }

    public MutationData mutationCtoT() { return mCtoTForward; }
    public MutationData mutationCtoNonT() { return mOtherForward; }
    public MutationData mutationGtoA() { return mGtoAReverse; }
    public MutationData mutationGtoNonA() { return mOtherReverse; }
    public List<MutationData> otherMutations() { return mAllCombinations; }

    // public List<MutationData> mutations() { return List.of(mCtoTForward, mOtherForward, mGtoAReverse, mOtherReverse); }

    public void processRead(final SAMRecord record)
    {
        int readIndex = CigarUtils.getReadIndexFromPosition(record.getAlignmentStart(), record.getCigar().getCigarElements(), mPosition);

        if(readIndex < 0 || readIndex >= record.getReadBases().length - 1)
            return;

        ++mTotalReads;

        byte cBase = record.getReadBases()[readIndex];
        byte gBase = record.getReadBases()[readIndex + 1];

        boolean cIsRef = cBase == DNA_C_BYTE;
        boolean cIsMeth = cBase == DNA_T_BYTE; // a candidate

        boolean gIsRef = gBase == DNA_G_BYTE;
        boolean gIsMeth = gBase == DNA_A_BYTE;

        if(cIsRef && gIsRef)
        {
            ++mRefCount;
            return;
        }

        byte cBaseQual = record.getBaseQualities()[readIndex];
        byte gBaseQual = record.getBaseQualities()[readIndex + 1];

        byte mutationQual;

        if(!cIsRef && !gIsRef)
        {
            mutationQual = (byte) ((cBaseQual + gBaseQual) / 2);
        }
        else
        {
            mutationQual = !cIsRef ? cBaseQual : gBaseQual;
        }

        if(record.getReadNegativeStrandFlag() == record.getMateNegativeStrandFlag())
        {
            addAnyMutationCount(cBase, gBase, null, mutationQual);
        }

        Orientation fragmentOrientation = fragmentOrientation(record);

        if(RD_LOGGER.isTraceEnabled())
        {
            boolean standardMeth = fragmentOrientation == Orientation.FORWARD ? (cIsMeth && gIsRef) : (gIsMeth && cIsRef);

            RD_LOGGER.trace("read({}) {} fragOrient({}) bases({}-{}) quals({}-{}) cStatus({}) gStatus({})",
                    record.getReadName(), standardMeth ? "STD_METH" : "OTHER", fragmentOrientation, cBase, gBase, cBaseQual, gBaseQual,
                    cIsRef ? "ref" : (cIsMeth ? "meth" : "alt"), gIsRef ? "ref" : (gIsMeth ? "meth" : "alt"));
        }

        if(fragmentOrientation == Orientation.FORWARD)
        {
            if(cIsMeth && gIsRef)
            {
                mCtoTForward.addCount(cBaseQual);
                return;
            }
            else
            {
                // mOtherForward.addCount(mutationQual);
            }
        }
        else
        {
            if(gIsMeth && cIsRef)
            {
                mGtoAReverse.addCount(gBaseQual);
                return;
            }
            else
            {
                // mOtherReverse.addCount(mutationQual);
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

    private static Orientation fragmentOrientation(final SAMRecord record)
    {
        if(record.getFirstOfPairFlag())
        {
            return !record.getReadNegativeStrandFlag() ? Orientation.FORWARD : Orientation.REVERSE;
        }
        else
        {
            return record.getReadNegativeStrandFlag() ? Orientation.FORWARD : Orientation.REVERSE;
        }
    }

    public String toString()
    {
        return format("%s:%d depth(%d ref=%d) C>T(%d) G>A(%d) other(%d)",
                mChromosome, mPosition, mTotalReads, mRefCount, mCtoTForward.Count, mGtoAReverse.Count,
                mAllCombinations.stream().mapToInt(x -> x.Count).sum());
    }

}
