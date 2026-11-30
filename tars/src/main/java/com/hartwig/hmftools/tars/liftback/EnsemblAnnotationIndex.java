package com.hartwig.hmftools.tars.liftback;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.tars.common.ContigEntry;

import org.jetbrains.annotations.Nullable;

// Annotated exons and introns from the sidecar's transcripts, for checking whether a position or junction is annotated.
public final class EnsemblAnnotationIndex
{
    private final Map<String, List<BaseRegion>> mExonsByChromosome;
    private final Map<ChrBaseRegion, Integer> mJunctionStrands;

    EnsemblAnnotationIndex(final Map<String, List<BaseRegion>> exonsByChromosome, final Map<ChrBaseRegion, Integer> junctionStrands)
    {
        mExonsByChromosome = exonsByChromosome;
        mJunctionStrands = Map.copyOf(junctionStrands);
    }

    public static EnsemblAnnotationIndex fromContigEntries(final List<ContigEntry> entries)
    {
        Map<String, List<BaseRegion>> exonsByChromosome = new HashMap<>();
        Map<ChrBaseRegion, Integer> junctionStrands = new HashMap<>();

        for(ContigEntry entry : entries)
        {
            exonsByChromosome.computeIfAbsent(entry.chromosome(), k -> new ArrayList<>()).addAll(entry.exonSpans());
            addJunctions(entry, junctionStrands);
        }

        for(Map.Entry<String, List<BaseRegion>> chromosomeExons : exonsByChromosome.entrySet())
        {
            chromosomeExons.setValue(mergeOverlappingExons(chromosomeExons.getValue()));
        }
        return new EnsemblAnnotationIndex(exonsByChromosome, junctionStrands);
    }

    private static void addJunctions(final ContigEntry entry, final Map<ChrBaseRegion, Integer> junctionStrands)
    {
        List<BaseRegion> exons = entry.exonSpans();
        for(int i = 0; i < exons.size() - 1; ++i)
        {
            int intronStart = exons.get(i).end() + 1;
            int intronEnd = exons.get(i + 1).start() - 1;
            if(intronEnd >= intronStart)
            {
                ChrBaseRegion intron = new ChrBaseRegion(entry.chromosome(), intronStart, intronEnd);
                junctionStrands.merge(intron, entry.strand(), (existing, incoming) -> existing.equals(incoming) ? existing : 0);
            }
        }
    }

    private static List<BaseRegion> mergeOverlappingExons(final List<BaseRegion> exons)
    {
        exons.sort(Comparator.comparingInt(BaseRegion::start));

        List<BaseRegion> merged = new ArrayList<>();
        for(BaseRegion exon : exons)
        {
            BaseRegion last = merged.isEmpty() ? null : merged.get(merged.size() - 1);
            if(last != null && exon.start() <= last.end() + 1)
            {
                last.setEnd(Math.max(last.end(), exon.end()));
            }
            else
            {
                merged.add(new BaseRegion(exon.start(), exon.end()));
            }
        }
        return merged;
    }

    public boolean containsExon(final String chromosome, final int pos)
    {
        List<BaseRegion> exons = mExonsByChromosome.get(chromosome);
        if(exons == null)
        {
            return false;
        }

        BaseRegion exon = exons.get(BaseRegion.binarySearch(pos, exons));
        return exon.containsPosition(pos);
    }

    public boolean containsJunction(final ChrBaseRegion intron)
    {
        return mJunctionStrands.containsKey(intron);
    }

    @Nullable
    public Orientation junctionStrand(final ChrBaseRegion intron)
    {
        int strand = mJunctionStrands.getOrDefault(intron, 0);
        return strand != 0 ? Orientation.fromByte((byte) strand) : null;
    }
}
