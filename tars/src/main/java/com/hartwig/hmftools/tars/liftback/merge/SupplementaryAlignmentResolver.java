package com.hartwig.hmftools.tars.liftback.merge;

import static com.hartwig.hmftools.tars.common.TarsConstants.DEFAULT_CONFIDENT_MAP_QUALITY;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.tars.liftback.AlignmentKey;
import com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;

import htsjdk.samtools.SAMRecord;

// Merges a read's supplementaries into its primary placements, then settles the supplementaries left over.
//   - addMergedAlignments: before the primary is chosen, each placement tries a splice merge, see README Step 2.2
//   - resolveSupplementaries: after it is chosen, picks each remaining supplementary's alignment, see README Step 2.1
public final class SupplementaryAlignmentResolver
{
    private final SupplementaryMerger mMerger;
    private final GenomicAlignmentScorer mAlignmentScorer;

    public SupplementaryAlignmentResolver(final SupplementaryMerger merger, final GenomicAlignmentScorer alignmentScorer)
    {
        mMerger = merger;
        mAlignmentScorer = alignmentScorer;
    }

    public LiftedRecord addMergedAlignments(
            final List<SAMRecord> records, final LiftedRecord primaryAlignments,
            final List<LiftedRecord> liftedRecords, final List<ChrBaseRegion> mateHintIntrons)
    {
        if(!primaryAlignments.hasPlacement())
        {
            return primaryAlignments;
        }

        List<RecordAlignment> supplementaries = supplementaryAlignments(records, liftedRecords);
        if(supplementaries.isEmpty())
        {
            return primaryAlignments;
        }

        SAMRecord primary = records.get(0);
        int readBasesHash = Arrays.hashCode(primary.getReadBases());
        List<LiftedAlignment> alignments = new ArrayList<>(primaryAlignments.liftedAlignments());
        Set<MergedAlignmentKey> mergedKeys = new HashSet<>();

        for(LiftedAlignment placement : primaryAlignments.liftedAlignments())
        {
            if(placement.dropped())
            {
                continue;
            }

            SupplementaryMerger.Result result = mMerger.merge(new SupplementaryMerger.Placement(
                    placement.liftedPosition().Chromosome, placement.forwardStrand(), primary.getReadLength(),
                    placement.liftedPosition().Position, placement.liftedCigar(), supplementaries,
                    readBasesHash, mateHintIntrons));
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

        return primaryAlignments.withLiftedAlignments(List.copyOf(alignments));
    }

    public Resolution resolveSupplementaries(
            final List<SAMRecord> records, final List<LiftedRecord> liftedRecords, final LiftedRecord primaryResult)
    {
        Set<Integer> absorbed = primaryResult.hasPlacement()
                ? Set.copyOf(primaryResult.primaryAlignment().mergedSupplementaryIndices()) : Set.of();

        List<LiftedRecord> resolved = pickSupplementaryAlignments(records, liftedRecords, primaryResult, absorbed);
        resolved = raiseSingleLocusMapQualities(records, resolved, absorbed);
        resolved = annotateSpliceStrands(resolved);
        return new Resolution(resolved, absorbed);
    }

    public static LiftedRecord raiseSingleLocusMapQuality(final LiftedRecord supplementary)
    {
        if(supplementary.hasPlacement() && supplementary.updatedMapQuality() == 0 && supplementary.xaTag() == null)
        {
            return supplementary.withMapQuality(DEFAULT_CONFIDENT_MAP_QUALITY);
        }
        return supplementary;
    }

    private static List<RecordAlignment> supplementaryAlignments(
            final List<SAMRecord> records, final List<LiftedRecord> liftedRecords)
    {
        List<RecordAlignment> alignments = new ArrayList<>();
        for(int i = 1; i < records.size(); ++i)
        {
            LiftedRecord lifted = liftedRecords.get(i);
            if(!lifted.hasPlacement())
            {
                continue;
            }

            for(int alignmentIndex = 0; alignmentIndex < lifted.liftedAlignments().size(); ++alignmentIndex)
            {
                LiftedAlignment alignment = lifted.liftedAlignments().get(alignmentIndex);
                if(!alignment.dropped())
                {
                    alignments.add(new RecordAlignment(i, alignmentIndex, alignment, records.get(i).getMappingQuality()));
                }
            }
        }
        return List.copyOf(alignments);
    }

    private List<LiftedRecord> pickSupplementaryAlignments(
            final List<SAMRecord> records, final List<LiftedRecord> liftedRecords,
            final LiftedRecord primaryResult, final Set<Integer> absorbed)
    {
        if(!primaryResult.hasPlacement())
        {
            return liftedRecords;
        }

        List<RecordAlignment> supplementaries = supplementaryAlignments(records, liftedRecords);
        if(supplementaries.isEmpty())
        {
            return liftedRecords;
        }

        LiftedAlignment primary = primaryResult.primaryAlignment();
        List<RecordAlignment> picked = SupplementaryAlignmentSelector.select(
                primary.liftedPosition().Chromosome, primary.forwardStrand(), primary.liftedPosition().Position, primary.liftedCigar(),
                Arrays.hashCode(records.get(0).getReadBases()), supplementaries);

        List<LiftedRecord> revised = new ArrayList<>(liftedRecords);
        for(RecordAlignment supplementary : picked)
        {
            int recordIndex = supplementary.recordIndex();
            LiftedRecord lifted = liftedRecords.get(recordIndex);
            if(absorbed.contains(recordIndex) || supplementary.alignmentIndex() == lifted.primaryIndex())
            {
                continue;
            }

            LiftedAlignment alignment = supplementary.alignment();
            int score = mAlignmentScorer.scoreRecord(alignment, records.get(recordIndex));
            revised.set(recordIndex, lifted.withPrimaryIndex(supplementary.alignmentIndex())
                    .withPrimaryAlignment(alignment.withGenomicScore(score)));
        }
        return revised;
    }

    private static List<LiftedRecord> raiseSingleLocusMapQualities(
            final List<SAMRecord> records, final List<LiftedRecord> liftedRecords, final Set<Integer> absorbed)
    {
        List<LiftedRecord> raised = new ArrayList<>(liftedRecords);
        for(int i = 1; i < records.size(); ++i)
        {
            if(!absorbed.contains(i))
            {
                raised.set(i, raiseSingleLocusMapQuality(liftedRecords.get(i)));
            }
        }
        return raised;
    }

    private List<LiftedRecord> annotateSpliceStrands(final List<LiftedRecord> liftedRecords)
    {
        List<LiftedRecord> annotated = new ArrayList<>(liftedRecords);
        for(int i = 0; i < liftedRecords.size(); ++i)
        {
            LiftedRecord lifted = liftedRecords.get(i);
            if(!lifted.hasPlacement() || !lifted.hasNCigar() || lifted.transcriptStrand() != null)
            {
                continue;
            }

            Orientation strand = mMerger.spliceStrand(lifted.finalChromosome(), lifted.finalPos(), lifted.finalCigar());
            if(strand != null)
            {
                annotated.set(i, lifted.withPrimaryAlignment(lifted.primaryAlignment().withTranscriptStrand(strand)));
            }
        }
        return annotated;
    }

    public record Resolution(List<LiftedRecord> liftedRecords, Set<Integer> absorbedSupplementaries)
    {
    }

    private record MergedAlignmentKey(AlignmentKey alignment, List<Integer> absorbedSupplementaries)
    {
        private MergedAlignmentKey
        {
            absorbedSupplementaries = List.copyOf(absorbedSupplementaries);
        }
    }
}
