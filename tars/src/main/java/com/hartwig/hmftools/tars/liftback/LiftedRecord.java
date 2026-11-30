package com.hartwig.hmftools.tars.liftback;

import java.util.ArrayList;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;

import com.hartwig.hmftools.common.genome.region.Orientation;

import org.jetbrains.annotations.Nullable;

// One record's lift-back result: its placements on the genome, which one is primary, and its MAPQ, see README Steps 0-3.
public record LiftedRecord(
        int updatedMapQuality,
        int primaryIndex,
        List<LiftedAlignment> liftedAlignments)
{
    private static final int NO_PRIMARY = -1;

    public static LiftedRecord unmapped()
    {
        return new LiftedRecord(0, NO_PRIMARY, List.of());
    }

    public boolean hasPlacement()
    {
        return primaryIndex >= 0;
    }

    public LiftedAlignment primaryAlignment()
    {
        return liftedAlignments.get(primaryIndex);
    }

    public String finalChromosome()
    {
        return primaryAlignment().liftedPosition().Chromosome;
    }

    public int finalPos()
    {
        return primaryAlignment().liftedPosition().Position;
    }

    public String finalCigar()
    {
        return primaryAlignment().liftedCigar();
    }

    public boolean negativeStrand()
    {
        return !primaryAlignment().forwardStrand();
    }

    public boolean hasNCigar()
    {
        return primaryAlignment().cigarHasN();
    }

    @Nullable
    public Orientation transcriptStrand()
    {
        return primaryAlignment().transcriptStrand();
    }

    public LiftedRecord withLiftedAlignments(final List<LiftedAlignment> alignments)
    {
        return new LiftedRecord(updatedMapQuality, primaryIndex, alignments);
    }

    public LiftedRecord withPrimaryAlignment(final LiftedAlignment alignment)
    {
        List<LiftedAlignment> revised = new ArrayList<>(liftedAlignments);
        revised.set(primaryIndex, alignment);
        return withLiftedAlignments(revised);
    }

    @Nullable
    public String xaTag()
    {
        LiftedAlignment primary = primaryAlignment();
        Set<String> altEntries = new LinkedHashSet<>();

        for(int i = 0; i < liftedAlignments.size(); ++i)
        {
            LiftedAlignment alignment = liftedAlignments.get(i);
            if(i == primaryIndex || alignment.overlaps(primary))
            {
                continue;
            }
            altEntries.add(alignment.toXaEntry());
        }

        return altEntries.isEmpty() ? null : String.join("", altEntries);
    }
}
