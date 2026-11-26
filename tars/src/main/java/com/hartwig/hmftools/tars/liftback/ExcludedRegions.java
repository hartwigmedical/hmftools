package com.hartwig.hmftools.tars.liftback;

import java.util.List;
import java.util.Map;

import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;

// Genomic contamination zones (rRNA / 7SL / acrocentric) loaded from a TSV of Chromosome/PosStart/PosEnd.
public final class ExcludedRegions
{
    private final Map<String, List<BaseRegion>> mRegionsByChromosome;

    ExcludedRegions(final Map<String, List<BaseRegion>> regionsByChromosome)
    {
        mRegionsByChromosome = regionsByChromosome;
    }

    public static ExcludedRegions load(final String filename)
    {
        Map<String, List<BaseRegion>> regions = ChrBaseRegion.loadChrBaseRegions(filename, false);
        if(regions == null)
        {
            throw new IllegalStateException(String.format("failed to read excluded regions file %s", filename));
        }
        return new ExcludedRegions(regions);
    }

    public boolean excludes(final String chromosome, final int posStart, final int posEnd)
    {
        List<BaseRegion> regions = mRegionsByChromosome.get(chromosome);
        if(regions == null)
        {
            return false;
        }

        BaseRegion region = regions.get(BaseRegion.binarySearch(posEnd, regions));
        return region.start() <= posEnd && region.end() >= posStart;
    }
}
