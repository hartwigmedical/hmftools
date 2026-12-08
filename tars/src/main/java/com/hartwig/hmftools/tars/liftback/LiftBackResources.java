package com.hartwig.hmftools.tars.liftback;

import com.hartwig.hmftools.common.genome.refgenome.RefGenomeSource;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryMerger;
import com.hartwig.hmftools.tars.liftback.overhang.OverhangGate;
import com.hartwig.hmftools.tars.liftback.select.AlignmentSelector;
import com.hartwig.hmftools.tars.liftback.translate.AlignmentLifter;

import org.jetbrains.annotations.Nullable;

// Built once in TarsApplication and shared by the liftback workers.
//   - shared: alignment lifter, annotation index, supplementary merge config, excluded regions
//   - per worker: createProcessor() opens a ref genome and builds that worker's processor
public final class LiftBackResources
{
    private final AlignmentLifter mAlignmentLifter;
    private final EnsemblAnnotationIndex mEnsemblAnnotationIndex;
    private final String mRefGenomeFile;
    private final int mSuppImpliedMinIntronLength;
    private final int mSuppImpliedMaxIntronLength;
    @Nullable
    private final ExcludedRegions mExcludedRegions;

    public LiftBackResources(
            final AlignmentLifter alignmentLifter, final EnsemblAnnotationIndex annotationIndex, final String refGenomeFile,
            final int suppImpliedMinIntronLength, final int suppImpliedMaxIntronLength,
            @Nullable final ExcludedRegions excludedRegions)
    {
        mAlignmentLifter = alignmentLifter;
        mEnsemblAnnotationIndex = annotationIndex;
        mRefGenomeFile = refGenomeFile;
        mSuppImpliedMinIntronLength = suppImpliedMinIntronLength;
        mSuppImpliedMaxIntronLength = suppImpliedMaxIntronLength;
        mExcludedRegions = excludedRegions;
    }

    public LiftBackGroupProcessor createProcessor()
    {
        RefGenomeSource refGenome = RefGenomeSource.loadRefGenome(mRefGenomeFile);
        if(refGenome == null)
        {
            throw new IllegalStateException(String.format("failed to load ref genome: %s", mRefGenomeFile));
        }

        SupplementaryMerger supplementaryMerger = new SupplementaryMerger(
                mEnsemblAnnotationIndex, refGenome, mSuppImpliedMinIntronLength, mSuppImpliedMaxIntronLength);
        GenomicAlignmentScorer alignmentScorer = new GenomicAlignmentScorer(refGenome);
        return new LiftBackGroupProcessor(
                mAlignmentLifter,
                new AlignmentSelector(mEnsemblAnnotationIndex, alignmentScorer),
                supplementaryMerger,
                new OverhangGate(refGenome, supplementaryMerger.spliceJunctions()),
                alignmentScorer,
                mExcludedRegions);
    }
}
