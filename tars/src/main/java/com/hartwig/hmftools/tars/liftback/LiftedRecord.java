package com.hartwig.hmftools.tars.liftback;

import java.util.ArrayList;
import java.util.List;

import com.hartwig.hmftools.common.genome.region.Orientation;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.SAMRecord;

// One record's lift-back result: its placements on the genome and which one is chosen, see README Steps 0-3.
public final class LiftedRecord
{
    private static final int INVALID_INDEX = -1;

    private final SAMRecord mRecord;
    private final int mMapQuality;
    private final int mChosenIndex;
    private final List<LiftedAlignment> mLiftedAlignments;

    public LiftedRecord(final SAMRecord record, final int mapQuality, final int chosenIndex, final List<LiftedAlignment> liftedAlignments)
    {
        mRecord = record;
        mMapQuality = mapQuality;
        mChosenIndex = chosenIndex;
        mLiftedAlignments = List.copyOf(liftedAlignments);
    }

    public static LiftedRecord buildUnmappedRecord(final SAMRecord record)
    {
        return new LiftedRecord(record, 0, INVALID_INDEX, List.of());
    }

    public SAMRecord record() { return mRecord; }
    public int mapQuality() { return mMapQuality; }
    public int chosenIndex() { return mChosenIndex; }
    public List<LiftedAlignment> liftedAlignments() { return mLiftedAlignments; }

    public boolean hasPlacement()
    {
        return mChosenIndex >= 0;
    }

    public LiftedAlignment chosenAlignment()
    {
        return mLiftedAlignments.get(mChosenIndex);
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
        return new LiftedRecord(mRecord, mMapQuality, mChosenIndex, alignments);
    }

    public LiftedRecord withChosenAlignment(final LiftedAlignment alignment)
    {
        List<LiftedAlignment> revised = new ArrayList<>(mLiftedAlignments);
        revised.set(mChosenIndex, alignment);
        return withLiftedAlignments(revised);
    }
}
