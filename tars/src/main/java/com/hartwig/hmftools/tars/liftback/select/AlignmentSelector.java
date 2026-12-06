package com.hartwig.hmftools.tars.liftback.select;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.ALIGNMENT_SCORE_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.XS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.getRequiredSamTag;
import static com.hartwig.hmftools.tars.common.TarsConstants.DEFAULT_CONFIDENT_MAP_QUALITY;
import static com.hartwig.hmftools.tars.common.TarsConstants.MIN_ALIGNMENT_SCORE;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.tars.liftback.AlignmentKey;
import com.hartwig.hmftools.tars.liftback.EnsemblAnnotationIndex;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.SAMRecord;

// Picks each read's primary from its bwa alignment, its XA alternates and any supplementary merges, then sets its MAPQ.
//   - keeps bwa's alignment when ref and tx alignments agree, or bwa gave a positive MAPQ and nothing merged
//   - otherwise: best genomic score, supplementary merge, junction over soft clip, then random
//   - a MAPQ 0 pair picks both mates together, see README Step 3; MAPQ rules in README Step 4
public final class AlignmentSelector
{
    private static final long LOCAL_PAIR_MAX_SEPARATION = 1000;

    private final EnsemblAnnotationIndex mEnsemblAnnotationIndex;

    public AlignmentSelector(final EnsemblAnnotationIndex annotationIndex)
    {
        mEnsemblAnnotationIndex = annotationIndex;
    }

    public PairSelection chooseMatePair(
            final List<SAMRecord> firstRecords, final List<LiftedRecord> firstLifted,
            final List<SAMRecord> secondRecords, final List<LiftedRecord> secondLifted)
    {
        boolean firstPlaced = !firstLifted.isEmpty() && firstLifted.get(0).hasPlacement();
        boolean secondPlaced = !secondLifted.isEmpty() && secondLifted.get(0).hasPlacement();

        // choose both mates' primaries together when both are placed, else each mate's on its own
        if(firstPlaced && secondPlaced)
        {
            return choosePair(
                    firstRecords.get(0).getMappingQuality(), firstLifted.get(0).liftedAlignments(),
                    secondRecords.get(0).getMappingQuality(), secondLifted.get(0).liftedAlignments(),
                    randomSeed(firstRecords.get(0).getReadName()));
        }

        Selection firstSelection = null;
        Selection secondSelection = null;
        if(firstPlaced)
        {
            firstSelection = choosePrimaryAlignment(firstRecords.get(0), firstLifted.get(0).liftedAlignments());
        }
        if(secondPlaced)
        {
            secondSelection = choosePrimaryAlignment(secondRecords.get(0), secondLifted.get(0).liftedAlignments());
        }
        return new PairSelection(firstSelection, secondSelection);
    }

    public List<LiftedRecord> selectAlignments(
            final List<SAMRecord> records, final List<LiftedRecord> liftedRecords, @Nullable final Selection primarySelection)
    {
        if(primarySelection == null)
        {
            return liftedRecords;
        }

        // primary: the chosen alignment; supplementary: the chosen alignment's Step 2.1 pick
        Map<Integer, Selection> selections = new HashMap<>(primarySelection.alignment().supplementaryPicks());
        selections.put(0, primarySelection);
        Set<Integer> absorbed = Set.copyOf(primarySelection.alignment().mergedSupplementaryIndices());

        List<LiftedRecord> selected = new ArrayList<>(liftedRecords.size());
        for(int i = 0; i < records.size(); ++i)
        {
            // merged into the chosen alignment; dropped
            if(absorbed.contains(i))
            {
                selected.add(LiftedRecord.unmapped());
                continue;
            }

            Selection selection = selections.get(i);
            if(selection != null)
            {
                selected.add(selectAlignment(records.get(i), liftedRecords.get(i).liftedAlignments(), selection));
            }
            else
            {
                selected.add(liftedRecords.get(i));
            }
        }
        return List.copyOf(selected);
    }

    public static boolean usesGenomicScore(final List<LiftedAlignment> alignments, final int inputMapQuality)
    {
        return !refAndTxAgree(alignments) && (inputMapQuality == 0 || hasSupplementaryMerge(alignments));
    }

    public Selection choosePrimaryAlignment(final SAMRecord record, final List<LiftedAlignment> alignments)
    {
        return choose(record.getMappingQuality(), alignments, randomSeed(record.getReadName()));
    }

    public LiftedRecord selectAlignment(
            final SAMRecord record, final List<LiftedAlignment> allAlignments, final Selection selection)
    {
        LiftedAlignment chosen = selection.alignment();
        List<LiftedAlignment> alignments = dropOtherMerges(allAlignments, chosen);
        int loci = countDistinctLoci(alignments, chosen);

        int inputMapQuality = record.getMappingQuality();
        boolean xsEqualsAs = inputMapQuality == 0 && xsEqualsAs(record);
        boolean inAnnotatedExon = mEnsemblAnnotationIndex.containsExon(
                chosen.liftedPosition().Chromosome, chosen.liftedPosition().Position);
        int mapQuality = updatedMapQuality(
                inputMapQuality, loci, xsEqualsAs, chosen.fromTxContig(), inAnnotatedExon, selection.randomTie());

        if(chosen.hasSupplementaryMerge())
        {
            mapQuality = loci == 1 ? DEFAULT_CONFIDENT_MAP_QUALITY : Math.max(mapQuality, chosen.mergedSupplementaryMapQuality());
        }

        return new LiftedRecord(mapQuality, alignments.indexOf(chosen), alignments);
    }

    static Selection choose(final int mapQuality, final List<LiftedAlignment> alignments, final int seed)
    {
        if(!usesGenomicScore(alignments, mapQuality))
        {
            return new Selection(alignments.get(0), false);
        }

        if(alignments.size() < 2)
        {
            return new Selection(alignments.get(0), false);
        }

        List<LiftedAlignment> contenders = topScoring(alignments);
        contenders = withSupplementaryMerge(contenders);
        LiftedAlignment junction = junctionOverSoftClip(contenders);
        if(junction != null)
        {
            contenders = List.of(junction);
        }

        LiftedAlignment winner = contenders.get(Math.floorMod(seed, contenders.size()));
        return new Selection(winner, contenders.size() > 1);
    }

    static boolean refAndTxAgree(final List<LiftedAlignment> alignments)
    {
        return alignments.size() == 1 && alignments.get(0).refAndTxAgree();
    }

    private static boolean hasSupplementaryMerge(final List<LiftedAlignment> alignments)
    {
        for(LiftedAlignment alignment : alignments)
        {
            if(alignment.hasSupplementaryMerge())
            {
                return true;
            }
        }
        return false;
    }

    private static List<LiftedAlignment> topScoring(final List<LiftedAlignment> placements)
    {
        int topScore = Integer.MIN_VALUE;
        for(LiftedAlignment placement : placements)
        {
            topScore = Math.max(topScore, placement.genomicScore());
        }

        List<LiftedAlignment> top = new ArrayList<>();
        Set<AlignmentKey> keys = new HashSet<>();
        for(LiftedAlignment placement : placements)
        {
            if(placement.genomicScore() == topScore && keys.add(placement.key()))
            {
                top.add(placement);
            }
        }
        return top;
    }

    private static List<LiftedAlignment> withSupplementaryMerge(final List<LiftedAlignment> contenders)
    {
        List<LiftedAlignment> merged = new ArrayList<>();
        for(LiftedAlignment contender : contenders)
        {
            if(contender.hasSupplementaryMerge())
            {
                merged.add(contender);
            }
        }
        return merged.isEmpty() ? contenders : merged;
    }

    @Nullable
    private static LiftedAlignment junctionOverSoftClip(final List<LiftedAlignment> contenders)
    {
        for(LiftedAlignment junction : contenders)
        {
            if(!junction.cigarHasN())
            {
                continue;
            }
            for(LiftedAlignment clipped : contenders)
            {
                if(clipped.liftedPosition().equals(junction.liftedPosition())
                        && clipped.cigarHasSoftClip()
                        && !clipped.cigarHasN())
                {
                    return junction;
                }
            }
        }
        return null;
    }

    private static int randomSeed(final String readName)
    {
        int hash = readName.hashCode();
        return hash ^ (hash >>> 16);
    }

    static PairSelection choosePair(
            final int firstMapQuality, final List<LiftedAlignment> firstAlignments,
            final int secondMapQuality, final List<LiftedAlignment> secondAlignments, final int seed)
    {
        List<AlignmentPair> pairs = bestPriorityPairs(
                pairOptions(firstMapQuality, firstAlignments, seed), pairOptions(secondMapQuality, secondAlignments, seed));

        List<AlignmentPair> contenders = topScoringPairs(pairs);
        contenders.sort(Comparator.comparing(AlignmentPair::sortKey));
        AlignmentPair winner = contenders.get(Math.floorMod(seed, contenders.size()));

        Set<AlignmentKey> firstKeys = new HashSet<>();
        Set<AlignmentKey> secondKeys = new HashSet<>();
        for(AlignmentPair pair : contenders)
        {
            firstKeys.add(pair.first().key());
            secondKeys.add(pair.second().key());
        }

        return new PairSelection(
                new Selection(winner.first(), firstKeys.size() > 1), new Selection(winner.second(), secondKeys.size() > 1));
    }

    private static List<LiftedAlignment> pairOptions(final int mapQuality, final List<LiftedAlignment> alignments, final int seed)
    {
        if(mapQuality > 0 || refAndTxAgree(alignments))
        {
            return List.of(choose(mapQuality, alignments, seed).alignment());
        }

        List<LiftedAlignment> options = new ArrayList<>();
        Set<AlignmentKey> keys = new HashSet<>();
        for(LiftedAlignment placement : alignments)
        {
            Integer genomicScore = placement.genomicScore();
            if(genomicScore != null && genomicScore >= MIN_ALIGNMENT_SCORE && keys.add(placement.key()))
            {
                options.add(placement);
            }
        }
        if(!options.isEmpty())
        {
            return options;
        }

        for(LiftedAlignment placement : alignments)
        {
            if(keys.add(placement.key()))
            {
                options.add(placement);
            }
        }
        return options;
    }

    private static List<AlignmentPair> bestPriorityPairs(
            final List<LiftedAlignment> firstOptions, final List<LiftedAlignment> secondOptions)
    {
        List<AlignmentPair> bestPairs = new ArrayList<>();
        PairPriority bestPriority = PairPriority.OTHER;

        for(LiftedAlignment first : firstOptions)
        {
            for(LiftedAlignment second : secondOptions)
            {
                PairPriority priority = matePairPriority(first, second);
                int comparison = priority.compareTo(bestPriority);
                if(comparison < 0)
                {
                    bestPairs.clear();
                    bestPriority = priority;
                }
                if(comparison <= 0)
                {
                    bestPairs.add(new AlignmentPair(first, second));
                }
            }
        }
        return bestPairs;
    }

    private static PairPriority matePairPriority(final LiftedAlignment first, final LiftedAlignment second)
    {
        if(!first.liftedPosition().Chromosome.equals(second.liftedPosition().Chromosome))
        {
            return PairPriority.OTHER;
        }

        long separation = first.alignedBlockDistance(second);
        if(separation <= LOCAL_PAIR_MAX_SEPARATION)
        {
            return new PairPriority(PairPriority.Category.LOCAL, separation);
        }

        int firstBreakend = first.forwardStrand() ? first.alignedEnd() : first.liftedPosition().Position;
        int secondBreakend = second.forwardStrand() ? second.alignedEnd() : second.liftedPosition().Position;
        Orientation firstOrientation = first.forwardStrand() ? Orientation.FORWARD : Orientation.REVERSE;
        Orientation secondOrientation = second.forwardStrand() ? Orientation.FORWARD : Orientation.REVERSE;
        return PairPriority.of(firstBreakend, firstOrientation, secondBreakend, secondOrientation, separation);
    }

    private static List<AlignmentPair> topScoringPairs(final List<AlignmentPair> pairs)
    {
        long topScore = Long.MIN_VALUE;
        for(AlignmentPair pair : pairs)
        {
            topScore = Math.max(topScore, pair.score());
        }

        List<AlignmentPair> top = new ArrayList<>();
        for(AlignmentPair pair : pairs)
        {
            if(pair.score() == topScore)
            {
                top.add(pair);
            }
        }
        return top;
    }

    private static List<LiftedAlignment> dropOtherMerges(final List<LiftedAlignment> alignments, final LiftedAlignment chosen)
    {
        List<LiftedAlignment> kept = new ArrayList<>(alignments.size());
        for(LiftedAlignment alignment : alignments)
        {
            if(alignment == chosen || !alignment.hasSupplementaryMerge())
            {
                kept.add(alignment);
            }
        }
        return kept;
    }

    static int countDistinctLoci(final List<LiftedAlignment> alignments, final LiftedAlignment chosen)
    {
        Map<String, List<int[]>> distinctSpans = new HashMap<>();
        distinctSpans.computeIfAbsent(chosen.liftedPosition().Chromosome, k -> new ArrayList<>())
                .add(new int[] { chosen.liftedPosition().Position, chosen.alignedEnd() });

        for(LiftedAlignment alignment : alignments)
        {
            if(alignment.overlaps(chosen))
            {
                continue;
            }
            distinctSpans.computeIfAbsent(alignment.liftedPosition().Chromosome, k -> new ArrayList<>())
                    .add(new int[] { alignment.liftedPosition().Position, alignment.alignedEnd() });
        }

        int loci = 0;
        for(List<int[]> spans : distinctSpans.values())
        {
            spans.sort(Comparator.comparingInt(s -> s[0]));
            int clusterEnd = -1;
            for(int[] span : spans)
            {
                if(span[0] > clusterEnd)
                {
                    ++loci;
                    clusterEnd = span[1];
                }
                else
                {
                    clusterEnd = Math.max(clusterEnd, span[1]);
                }
            }
        }
        return loci;
    }

    private static boolean xsEqualsAs(final SAMRecord record)
    {
        int alignmentScore = getRequiredSamTag(record, ALIGNMENT_SCORE_ATTRIBUTE, SAMRecord::getIntegerAttribute);
        int suboptimalScore = getRequiredSamTag(record, XS_ATTRIBUTE, SAMRecord::getIntegerAttribute);
        return suboptimalScore == alignmentScore;
    }

    static int updatedMapQuality(
            final int inputMapQuality, final int loci, final boolean xsEqualsAs,
            final boolean fromTxContig, final boolean inAnnotatedExon, final boolean randomTie)
    {
        boolean confident = inputMapQuality == 0 && !randomTie && loci == 1
                && (!xsEqualsAs || fromTxContig || inAnnotatedExon);

        return confident ? DEFAULT_CONFIDENT_MAP_QUALITY : inputMapQuality;
    }

    public record Selection(LiftedAlignment alignment, boolean randomTie)
    {
    }

    public record PairSelection(@Nullable Selection first, @Nullable Selection second)
    {
    }

    private record AlignmentPair(LiftedAlignment first, LiftedAlignment second)
    {
        long score()
        {
            long firstScore = first.genomicScore() != null ? first.genomicScore() : 0;
            long secondScore = second.genomicScore() != null ? second.genomicScore() : 0;
            return firstScore + secondScore;
        }

        String sortKey()
        {
            String firstKey = first.key().toString();
            String secondKey = second.key().toString();
            return firstKey.compareTo(secondKey) <= 0
                    ? firstKey + '|' + secondKey
                    : secondKey + '|' + firstKey;
        }
    }
}
