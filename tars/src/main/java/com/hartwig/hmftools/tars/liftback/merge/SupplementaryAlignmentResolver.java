package com.hartwig.hmftools.tars.liftback.merge;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.tars.liftback.AlignmentKey;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryMerger.SupplementaryRecord;

import htsjdk.samtools.SAMRecord;

// Merges supplementaries into the primary's placements, see README Step 2.
public final class SupplementaryAlignmentResolver
{
    private final SupplementaryMerger mMerger;

    public SupplementaryAlignmentResolver(final SupplementaryMerger merger)
    {
        mMerger = merger;
    }

    public LiftedRecord addMergedAlignments(final List<SAMRecord> records, final List<LiftedRecord> liftedRecords)
    {
        LiftedRecord liftedPrimary = liftedRecords.get(0);
        if(!liftedPrimary.hasPlacement())
        {
            return liftedPrimary;
        }

        List<SupplementaryRecord> supplementaries = SupplementaryAlignmentSelector.candidates(records, liftedRecords);
        if(supplementaries.isEmpty())
        {
            return liftedPrimary;
        }

        SAMRecord primary = records.get(0);
        int readBasesHash = Arrays.hashCode(primary.getReadBases());
        List<LiftedAlignment> alignments = new ArrayList<>(liftedPrimary.liftedAlignments());
        Set<MergedAlignmentKey> mergedKeys = new HashSet<>();

        for(LiftedAlignment placement : liftedPrimary.liftedAlignments())
        {
            SupplementaryMerger.Result result = mMerger.merge(new SupplementaryMerger.Placement(
                    placement.liftedPosition().Chromosome, placement.forwardStrand(), primary.getReadLength(),
                    placement.liftedPosition().Position, placement.liftedCigar(), supplementaries,
                    readBasesHash));
            if(!result.merged())
            {
                continue;
            }

            int supplementaryMapQuality = 0;
            for(Integer recordIndex : result.absorbedSupplementaryIndices())
            {
                supplementaryMapQuality = Math.max(supplementaryMapQuality, records.get(recordIndex).getMappingQuality());
            }

            LiftedAlignment merged = placement.withSupplementaryMerge(
                    result.mergedStart(), result.mergedCigar(), result.absorbedSupplementaryIndices(),
                    result.introducedIntrons(), supplementaryMapQuality, result.spliceStrand());
            if(mergedKeys.add(new MergedAlignmentKey(merged.key(), result.absorbedSupplementaryIndices())))
            {
                alignments.add(merged);
            }
        }

        List<LiftedAlignment> candidates = new ArrayList<>(alignments.size());
        for(LiftedAlignment candidate : alignments)
        {
            candidates.add(candidate.withSupplementaryPicks(
                    SupplementaryAlignmentSelector.picksFor(candidate, supplementaries, readBasesHash)));
        }
        return liftedPrimary.withLiftedAlignments(List.copyOf(candidates));
    }

    public LiftedRecord annotateSpliceStrand(final LiftedRecord lifted)
    {
        if(!lifted.hasPlacement() || !lifted.hasNCigar() || lifted.transcriptStrand() != null)
        {
            return lifted;
        }

        Orientation strand = mMerger.spliceStrand(lifted.finalChromosome(), lifted.finalPos(), lifted.finalCigar());
        return strand != null ? lifted.withPrimaryAlignment(lifted.primaryAlignment().withTranscriptStrand(strand)) : lifted;
    }

    private record MergedAlignmentKey(AlignmentKey alignment, List<Integer> absorbedSupplementaries)
    {
        private MergedAlignmentKey
        {
            absorbedSupplementaries = List.copyOf(absorbedSupplementaries);
        }
    }
}
