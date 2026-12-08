package com.hartwig.hmftools.tars.liftback.merge;

import static com.hartwig.hmftools.common.sv.StartEndIterator.SE_END;
import static com.hartwig.hmftools.common.sv.StartEndIterator.SE_START;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import com.hartwig.hmftools.tars.liftback.AlignmentKey;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;

// Merges supplementaries into the primary's placements, see README Step 2.
public final class SupplementaryAlignmentResolver
{
    private final SupplementaryMerger mMerger;

    public SupplementaryAlignmentResolver(final SupplementaryMerger merger)
    {
        mMerger = merger;
    }

    public void resolveSupplementaries(final List<LiftedRecord> liftedRecords)
    {
        if(liftedRecords.size() < 2 || !liftedRecords.get(0).hasPlacement())
        {
            return;
        }

        LiftedRecord liftedPrimary = liftedRecords.get(0);
        byte[] readBases = liftedPrimary.record().getReadBases();
        int readBasesHash = Arrays.hashCode(readBases); // for tie breaks

        List<LiftedAlignment> placements = new ArrayList<>();
        Map<MergedAlignmentKey, LiftedAlignment> merges = new LinkedHashMap<>();
        for(LiftedAlignment placement : liftedPrimary.liftedAlignments())
        {
            // 2.1: pick one alignment per supplementary record
            LiftedAlignment pickedPlacement = placement.withSupplementaryPicks(
                    SupplementaryAlignmentSelector.pickMainAlignments(placement, liftedRecords, readBasesHash));
            placements.add(pickedPlacement);

            // 2.2: merge a supplementary at each soft clip, start then end, the end merge building on the start one
            LiftedAlignment mergedPlacement = pickedPlacement;
            for(int se = SE_START; se <= SE_END; ++se)
            {
                LiftedAlignment softClipMerge = mMerger.mergeAtSoftClip(
                        pickedPlacement, mergedPlacement, liftedRecords, readBases.length, readBasesHash, se == SE_START);
                if(softClipMerge != null)
                {
                    mergedPlacement = softClipMerge;
                }
            }

            if(mergedPlacement.hasSupplementaryMerge())
            {
                merges.putIfAbsent(
                        new MergedAlignmentKey(mergedPlacement.key(), mergedPlacement.mergedSupplementaryIndices()), mergedPlacement);
            }
        }

        // merges follow all placements; a random tie pick depends on this order
        placements.addAll(merges.values());
        liftedRecords.set(0, liftedPrimary.withLiftedAlignments(placements));
    }

    private record MergedAlignmentKey(AlignmentKey alignment, List<Integer> absorbedSupplementaries)
    {
        private MergedAlignmentKey
        {
            absorbedSupplementaries = List.copyOf(absorbedSupplementaries);
        }
    }
}
