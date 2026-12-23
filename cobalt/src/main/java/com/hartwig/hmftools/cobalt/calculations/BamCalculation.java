package com.hartwig.hmftools.cobalt.calculations;

import static com.hartwig.hmftools.cobalt.CobaltConstants.GC_BUCKET_MAX;
import static com.hartwig.hmftools.cobalt.CobaltConstants.GC_BUCKET_MIN;

import com.google.common.collect.ArrayListMultimap;
import com.google.common.collect.ListMultimap;
import com.google.common.collect.MultimapBuilder;
import com.hartwig.hmftools.cobalt.consolidation.ResultsConsolidator;
import com.hartwig.hmftools.cobalt.count.DepthReading;
import com.hartwig.hmftools.cobalt.normalisers.ReadDepthStatisticsNormaliser;
import com.hartwig.hmftools.cobalt.normalisers.ResultsNormaliser;
import com.hartwig.hmftools.cobalt.targeted.CobaltScope;
import com.hartwig.hmftools.common.cobalt.GcMedianReadDepth;
import com.hartwig.hmftools.common.genome.chromosome.HumanChromosome;

abstract class BamCalculation
{
    private final ListMultimap<HumanChromosome, CobaltWindow> WindowsByChromosome = ArrayListMultimap.create();
    private final GCPailsList mGCPailsList = new GCPailsList();
    private final WindowStatuses mGenomeFilter;
    protected final CobaltScope Scope;
    private GcBucketStatistics BucketStatistics;
    final ReadDepthStatisticsNormaliser MeanNormaliser;
    private final ResultsNormaliser FinalNormaliser;

    BamCalculation(final WindowStatuses genomeFilter, final CobaltScope scope)
    {
        mGenomeFilter = genomeFilter;
        Scope = scope;
        MeanNormaliser = createReadDepthsNormaliser();
        FinalNormaliser = createFinalNormaliser();
    }

    void addReading(final HumanChromosome chromosome, DepthReading readDepth)
    {
        // The genome filter takes into account gc mappability, excluded pseudo-gene regions
        // and excluded non-diploid regions, depending on the mode.
        final boolean isExcluded = mGenomeFilter.exclude(chromosome, readDepth);
        // All windows will be on-target in whole-genome mode.
        final boolean isInTargetRegion = Scope.onTarget(chromosome, readDepth.StartPosition);
        final CobaltWindow rawWindow = new CobaltWindow(chromosome, readDepth, isExcluded, isInTargetRegion);
        final CobaltWindow gcCorrectedWindow = rawWindow.correctedByReferenceValue(mGenomeFilter);
        final GCPail bucket = mGCPailsList.getGCPail(gcCorrectedWindow.GcContent);
        // Assign a bucket to the window, recording the GC statistics at the same time.
        // The bucket will be set to null in the bucketed window for excluded or off-target readings.
        final CobaltWindow bucketedWindow = gcCorrectedWindow.bucketed(bucket);
        WindowsByChromosome.put(chromosome, bucketedWindow);
    }

    ListMultimap<HumanChromosome, BamRatio> calculateRatios()
    {
        BucketStatistics = new GcBucketStatistics(mGCPailsList, GC_BUCKET_MIN, GC_BUCKET_MAX);
        // Enum key order keeps normaliser sums across chromosomes, and so the output, deterministic.
        ListMultimap<HumanChromosome, BamRatio> bamResults =
                MultimapBuilder.enumKeys(HumanChromosome.class).arrayListValues().build();

        WindowsByChromosome.forEach((chromosome, window) ->
        {
            // Windows are converted to BamRatios. The essential values of a BamRatio are its ratio
            // and whether it is included (not masked out due to mapability, GC, targeted mode).

            // Subsequent normalisation steps adjust the ratio value, but excluded BamRatios have a ratio fixed at -1.
            BamRatio bamRatio = window.toBamRatio();

            // Normalise by the GC factor for the window's bucket. This will set the ratio to -1.0 if the bucket is null.
            bamRatio.normaliseForGc(BucketStatistics.medianReadDepth(window.GcBucket));

            // Target region normalisation (does nothing in whole genome mode)
            bamRatio.applyEnrichment(Scope.findRegionEnrichment(chromosome, window.Position));
            bamResults.put(chromosome, bamRatio);
        });

        // Apply the remaining normalisation and consolidation steps. Some of these are no-ops depending on the mode.
        BamRatios bamRatios = new BamRatios(bamResults);
        bamRatios.normalise(MeanNormaliser);
        bamRatios.consolidate(consolidator());
        bamRatios.normalise(megaBaseScaleNormaliser());
        bamRatios.normalise(FinalNormaliser);
        return bamRatios.Ratios;
    }

    GcMedianReadDepth medianReadDepths()
    {
        return new GcMedianReadDepth(MeanNormaliser.readDepthMean(), MeanNormaliser.readDepthMedian(), BucketStatistics.bucketToMedianReadDepth());
    }

    abstract ReadDepthStatisticsNormaliser createReadDepthsNormaliser();

    abstract ResultsNormaliser megaBaseScaleNormaliser();

    ResultsNormaliser createFinalNormaliser()
    {
        return Scope.finalNormaliser();
    }

    abstract ResultsConsolidator consolidator();
}
