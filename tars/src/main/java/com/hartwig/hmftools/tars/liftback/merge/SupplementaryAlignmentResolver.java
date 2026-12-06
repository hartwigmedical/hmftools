package com.hartwig.hmftools.tars.liftback.merge;

import static com.hartwig.hmftools.common.sv.StartEndIterator.SE_END;
import static com.hartwig.hmftools.common.sv.StartEndIterator.SE_START;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import com.hartwig.hmftools.tars.liftback.AlignmentKey;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.select.AlignmentSelector;

// Merges supplementaries into the primary's placements, see README Step 2.
public final class SupplementaryAlignmentResolver
{
    private final SupplementaryMerger mMerger;

    public SupplementaryAlignmentResolver(final SupplementaryMerger merger)
    {
        mMerger = merger;
    }

    public LiftedRecord addMergedAlignments(final List<LiftedRecord> liftedRecords, final byte[] readBases)
    {
        LiftedRecord liftedPrimary = liftedRecords.get(0);
        if(!liftedPrimary.hasPlacement() || liftedRecords.size() == 1)
        {
            return liftedPrimary;
        }

        int readBasesHash = Arrays.hashCode(readBases);
        List<LiftedAlignment> alignments = new ArrayList<>();
        List<LiftedAlignment> mergedAlignments = new ArrayList<>();
        Set<MergedAlignmentKey> mergedKeys = new HashSet<>();

        for(LiftedAlignment placement : liftedPrimary.liftedAlignments())
        {
            // 2.1: pick one alignment per supplementary record
            Map<Integer, AlignmentSelector.Selection> picks = SupplementaryAlignmentSelector.pickMainAlignments(
                    placement, liftedRecords, readBasesHash);
            LiftedAlignment placementWithPicks = placement.withSupplementaryPicks(picks);
            alignments.add(placementWithPicks);

            LiftedAlignment merged = placementWithPicks;
            for(int se = SE_START; se <= SE_END; ++se)
            {
                LiftedAlignment softClipMerge = mMerger.mergeAtSoftClip(
                        placementWithPicks, merged, liftedRecords, readBases.length, readBasesHash, se == SE_START);
                if(softClipMerge != null)
                {
                    merged = softClipMerge;
                }
            }

            if(merged.hasSupplementaryMerge()
                    && mergedKeys.add(new MergedAlignmentKey(merged.key(), merged.mergedSupplementaryIndices())))
            {
                mergedAlignments.add(merged);
            }
        }

        // merges follow all placements; a random tie pick depends on this order
        alignments.addAll(mergedAlignments);
        return liftedPrimary.withLiftedAlignments(List.copyOf(alignments));
    }

    private record MergedAlignmentKey(AlignmentKey alignment, List<Integer> absorbedSupplementaries)
    {
        private MergedAlignmentKey
        {
            absorbedSupplementaries = List.copyOf(absorbedSupplementaries);
        }
    }
}
