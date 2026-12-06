package com.hartwig.hmftools.tars.liftback;

import com.hartwig.hmftools.common.genome.refgenome.RefGenomeSource;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryMerger;
import com.hartwig.hmftools.tars.liftback.overhang.OverhangGate;
import com.hartwig.hmftools.tars.liftback.select.AlignmentSelector;
import com.hartwig.hmftools.tars.liftback.translate.LiftedRecordBuilder;

import org.jetbrains.annotations.Nullable;

// Built once in TarsApplication and shared by the liftback workers.
//   - shared: lifted record builder, alignment selector, annotation index, supplementary merge config, excluded regions
//   - per worker: createProcessor() opens a ref genome and builds that worker's processor
public final class LiftBackResources
{
    private final LiftedRecordBuilder mLiftedRecordBuilder;
    private final AlignmentSelector mAlignmentSelector;
    private final EnsemblAnnotationIndex mEnsemblAnnotationIndex;
    private final String mRefGenomeFile;
    private final int mSuppImpliedMinIntronLength;
    private final int mSuppImpliedMaxIntronLength;
    @Nullable
    private final ExcludedRegions mExcludedRegions;

    public LiftBackResources(
            final LiftedRecordBuilder liftedRecordBuilder, final AlignmentSelector alignmentSelector,
            final EnsemblAnnotationIndex annotationIndex, final String refGenomeFile,
            final int suppImpliedMinIntronLength, final int suppImpliedMaxIntronLength,
            @Nullable final ExcludedRegions excludedRegions)
    {
        mLiftedRecordBuilder = liftedRecordBuilder;
        mAlignmentSelector = alignmentSelector;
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

        return new LiftBackGroupProcessor(
                mLiftedRecordBuilder,
                mAlignmentSelector,
                new SupplementaryMerger(mEnsemblAnnotationIndex, refGenome, mSuppImpliedMinIntronLength, mSuppImpliedMaxIntronLength),
                new OverhangGate(refGenome),
                new GenomicAlignmentScorer(refGenome),
                mExcludedRegions);
    }
}
