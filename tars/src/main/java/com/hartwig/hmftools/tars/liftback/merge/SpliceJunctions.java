package com.hartwig.hmftools.tars.liftback.merge;

import static com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer.referenceBases;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeInterface;
import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.tars.liftback.EnsemblAnnotationIndex;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;

// Ranks a candidate intron by annotation or splice motif, and gives an intron's strand for the XS tag, see README Step 2.2b.
public class SpliceJunctions
{
    private final EnsemblAnnotationIndex mEnsemblAnnotationIndex;
    private final RefGenomeInterface mRefGenome;

    public SpliceJunctions(final EnsemblAnnotationIndex annotationIndex, final RefGenomeInterface refGenome)
    {
        mEnsemblAnnotationIndex = annotationIndex;
        mRefGenome = refGenome;
    }

    public Tier tier(final ChrBaseRegion intron)
    {
        if(mEnsemblAnnotationIndex.containsJunction(intron))
        {
            return Tier.ANNOTATED;
        }
        return motifTier(spliceMotif(intron));
    }

    private String spliceMotif(final ChrBaseRegion intron)
    {
        byte[] intronStart = referenceBases(mRefGenome, intron.Chromosome, intron.start(), intron.start() + 1);
        byte[] intronEnd = referenceBases(mRefGenome, intron.Chromosome, intron.end() - 1, intron.end());

        // the reference is soft-masked, so repeat-region bases arrive lower case
        return (new String(intronStart) + "-" + new String(intronEnd)).toUpperCase();
    }

    static Tier motifTier(final String motif)
    {
        SpliceMotif spliceMotif = SpliceMotif.fromBases(motif);
        return spliceMotif != null ? spliceMotif.tier() : Tier.NONE;
    }

    @Nullable
    public Orientation strand(final ChrBaseRegion intron)
    {
        Orientation annotatedStrand = mEnsemblAnnotationIndex.junctionStrand(intron);
        if(annotatedStrand != null)
        {
            return annotatedStrand;
        }
        return motifStrand(spliceMotif(intron));
    }

    @Nullable
    static Orientation motifStrand(final String motif)
    {
        SpliceMotif spliceMotif = SpliceMotif.fromBases(motif);
        return spliceMotif != null ? spliceMotif.strand() : null;
    }

    @Nullable
    public Orientation spliceStrand(final String chromosome, final int start, final String cigar)
    {
        int referencePosition = start;
        Orientation strand = null;
        for(CigarElement element : CigarUtils.cigarElementsFromStr(cigar))
        {
            if(element.getOperator() == CigarOperator.N)
            {
                Orientation intronStrand = strand(new ChrBaseRegion(
                        chromosome, referencePosition, referencePosition + element.getLength() - 1));
                if(intronStrand == null || strand != null && strand != intronStrand)
                {
                    return null;
                }
                strand = intronStrand;
            }
            if(element.getOperator().consumesReferenceBases())
            {
                referencePosition += element.getLength();
            }
        }
        return strand;
    }

    public enum Tier
    {
        NONE,
        SEMI_CANONICAL,
        CANONICAL,
        ANNOTATED
    }

    enum SpliceMotif
    {
        GT_AG("GT-AG", Tier.CANONICAL, Orientation.FORWARD),
        CT_AC("CT-AC", Tier.CANONICAL, Orientation.REVERSE),
        GC_AG("GC-AG", Tier.SEMI_CANONICAL, Orientation.FORWARD),
        CT_GC("CT-GC", Tier.SEMI_CANONICAL, Orientation.REVERSE),
        AT_AC("AT-AC", Tier.SEMI_CANONICAL, Orientation.FORWARD),
        GT_AT("GT-AT", Tier.SEMI_CANONICAL, Orientation.REVERSE);

        private final String mBases;
        private final Tier mTier;
        private final Orientation mStrand;

        SpliceMotif(final String bases, final Tier tier, final Orientation strand)
        {
            mBases = bases;
            mTier = tier;
            mStrand = strand;
        }

        public Tier tier() { return mTier; }
        public Orientation strand() { return mStrand; }

        @Nullable
        public static SpliceMotif fromBases(final String bases)
        {
            for(SpliceMotif motif : values())
            {
                if(motif.mBases.equals(bases))
                {
                    return motif;
                }
            }
            return null;
        }
    }
}
