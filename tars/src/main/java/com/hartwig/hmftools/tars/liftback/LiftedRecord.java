package com.hartwig.hmftools.tars.liftback;

import java.util.ArrayList;
import java.util.List;

import com.hartwig.hmftools.common.genome.region.Orientation;

import org.jetbrains.annotations.Nullable;

// One record's lift-back result: its placements on the genome, which one is primary, and its MAPQ, see README Steps 0-3.
public record LiftedRecord(
        int mapQuality,
        int chosenIndex,
        List<LiftedAlignment> liftedAlignments)
{
    private static final int INVALID_INDEX = -1;

    public LiftedRecord
    {
        liftedAlignments = List.copyOf(liftedAlignments);
    }

    public static LiftedRecord unmapped()
    {
        return new LiftedRecord(0, INVALID_INDEX, List.of());
    }

    public boolean hasPlacement()
    {
        return chosenIndex >= 0;
    }

    public LiftedAlignment chosenAlignment()
    {
        return liftedAlignments.get(chosenIndex);
    }

    public String finalChromosome()
    {
        return chosenAlignment().liftedPosition().Chromosome;
    }

    public int finalPos()
    {
        return chosenAlignment().liftedPosition().Position;
    }

    public String finalCigar()
    {
        return chosenAlignment().liftedCigar();
    }

    public boolean negativeStrand()
    {
        return !chosenAlignment().forwardStrand();
    }

    public boolean hasNCigar()
    {
        return chosenAlignment().cigarHasN();
    }

    @Nullable
    public Orientation transcriptStrand()
    {
        return chosenAlignment().transcriptStrand();
    }

    public LiftedRecord withLiftedAlignments(final List<LiftedAlignment> alignments)
    {
        return new LiftedRecord(mapQuality, chosenIndex, alignments);
    }

    public LiftedRecord withChosenAlignment(final LiftedAlignment alignment)
    {
        List<LiftedAlignment> revised = new ArrayList<>(liftedAlignments);
        revised.set(chosenIndex, alignment);
        return withLiftedAlignments(revised);
    }
}
