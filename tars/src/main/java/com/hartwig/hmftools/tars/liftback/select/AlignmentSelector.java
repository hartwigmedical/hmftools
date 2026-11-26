package com.hartwig.hmftools.tars.liftback.select;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.ALIGNMENT_SCORE_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.XS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.getRequiredSamTag;
import static com.hartwig.hmftools.tars.common.TarsConstants.DEFAULT_CONFIDENT_MAP_QUALITY;
import static com.hartwig.hmftools.tars.common.TarsConstants.LOCAL_SV_MAX_LENGTH;
import static com.hartwig.hmftools.tars.common.TarsConstants.PRIMARY_AS_UNMAP_THRESHOLD;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.tars.common.ContigEntry;
import com.hartwig.hmftools.tars.liftback.AlignmentKey;
import com.hartwig.hmftools.tars.liftback.EnsemblAnnotationIndex;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.overhang.OverhangGate;
import com.hartwig.hmftools.tars.liftback.translate.AlignmentLifter;
import com.hartwig.hmftools.tars.liftback.translate.ContigTranslator;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.SAMRecord;

// Picks each read's primary from its own alignment, its XA alternates and any supplementary merges, then sets its MAPQ.
//   - keeps bwa's alignment when ref and tx alignments agree, or bwa gave a positive MAPQ and nothing merged
//   - otherwise: best genomic score, closest to the mate, supplementary merge, junction over soft clip, then random
//   - a MAPQ 0 pair picks both mates together, see README Step 3; MAPQ rules in README Step 4
public final class AlignmentSelector
{
    private static final long LOCAL_PAIR_MAX_SEPARATION = 1000;

    private final AlignmentLifter mAlignmentLifter;
    private final EnsemblAnnotationIndex mEnsemblAnnotationIndex;

    public AlignmentSelector(final List<ContigEntry> entries, final EnsemblAnnotationIndex annotationIndex)
    {
        mAlignmentLifter = new AlignmentLifter(entries);
        mEnsemblAnnotationIndex = annotationIndex;
    }

    public ContigTranslator contigTranslator()
    {
        return mAlignmentLifter.translator();
    }

    public LiftedRecord liftPrimaryAlignments(final SAMRecord record, final OverhangGate overhangGate)
    {
        return mAlignmentLifter.liftPrimary(record, overhangGate);
    }

    public LiftedRecord liftSupplementaryAlignment(final SAMRecord record, final OverhangGate overhangGate)
    {
        return mAlignmentLifter.liftSupplementary(record, overhangGate);
    }

    public static boolean usesGenomicScore(final List<LiftedAlignment> alignments, final int inputMapQuality)
    {
        return !refAndTxAgree(alignments) && (inputMapQuality == 0 || hasSupplementaryMerge(alignments));
    }

    public Selection choosePrimaryAlignment(
            final SAMRecord record, final List<LiftedAlignment> alignments, @Nullable final LiftedRecord mate)
    {
        return choose(record.getMappingQuality(), alignments, randomSeed(record.getReadName()), mate);
    }

    public PairSelection chooseMatePair(
            final SAMRecord first, final List<LiftedAlignment> firstAlignments,
            final SAMRecord second, final List<LiftedAlignment> secondAlignments)
    {
        return choosePair(
                first.getMappingQuality(), firstAlignments, second.getMappingQuality(), secondAlignments,
                randomSeed(first.getReadName()));
    }

    public LiftedRecord selectPrimaryAlignment(
            final SAMRecord record, final List<LiftedAlignment> allAlignments, final Selection selection)
    {
        LiftedAlignment primary = selection.alignment();
        List<LiftedAlignment> alignments = dropOtherMerges(allAlignments, primary);
        int loci = countDistinctLoci(placements(alignments), primary);

        int inputMapQuality = record.getMappingQuality();
        boolean xsEqualsAs = inputMapQuality == 0 && xsEqualsAs(record);
        boolean inAnnotatedExon = mEnsemblAnnotationIndex.containsExon(
                primary.liftedPosition().Chromosome, primary.liftedPosition().Position);
        int mapQuality = primaryMapQuality(
                inputMapQuality, loci, xsEqualsAs, primary.fromTxContig(), inAnnotatedExon, selection.randomTie());

        if(primary.hasSupplementaryMerge())
        {
            mapQuality = loci == 1 ? DEFAULT_CONFIDENT_MAP_QUALITY : Math.max(mapQuality, primary.mergedSupplementaryMapQuality());
        }

        return new LiftedRecord(mapQuality, loci, alignments.indexOf(primary), alignments);
    }

    static Selection choose(
            final int mapQuality, final List<LiftedAlignment> alignments, final int seed, @Nullable final LiftedRecord mate)
    {
        if(refAndTxAgree(alignments) || (mapQuality > 0 && !hasSupplementaryMerge(alignments)))
        {
            return new Selection(alignments.get(0), false);
        }

        List<LiftedAlignment> placements = placements(alignments);
        if(placements.size() < 2)
        {
            return new Selection(alignments.get(0), false);
        }

        List<LiftedAlignment> contenders = topScoring(placements);
        contenders = closestToMate(contenders, mate);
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
        Set<AlignmentKey.Locus> loci = new HashSet<>();
        Set<String> distinctCigars = new HashSet<>();
        boolean hasRef = false;
        boolean hasTx = false;

        for(LiftedAlignment alignment : placements(alignments))
        {
            if(alignment.cigarHasN())
            {
                return false;
            }

            loci.add(alignment.key().locus());
            distinctCigars.add(alignment.liftedCigar());

            if(alignment.fromTxContig())
            {
                hasTx = true;
            }
            else
            {
                hasRef = true;
            }
        }

        return hasRef && hasTx && loci.size() == 1 && distinctCigars.size() == 1;
    }

    private static List<LiftedAlignment> placements(final List<LiftedAlignment> alignments)
    {
        List<LiftedAlignment> placements = new ArrayList<>(alignments.size());
        for(LiftedAlignment alignment : alignments)
        {
            if(!alignment.dropped())
            {
                placements.add(alignment);
            }
        }
        return placements;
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

    private static List<LiftedAlignment> closestToMate(final List<LiftedAlignment> contenders, @Nullable final LiftedRecord mate)
    {
        if(mate == null || !mate.hasPlacement())
        {
            return contenders;
        }

        int closestDistance = Integer.MAX_VALUE;
        for(LiftedAlignment contender : contenders)
        {
            closestDistance = Math.min(closestDistance, mateDistance(contender, mate));
        }
        if(closestDistance > LOCAL_SV_MAX_LENGTH)
        {
            return contenders;
        }

        List<LiftedAlignment> closest = new ArrayList<>();
        for(LiftedAlignment contender : contenders)
        {
            if(mateDistance(contender, mate) == closestDistance)
            {
                closest.add(contender);
            }
        }
        return closest;
    }

    private static int mateDistance(final LiftedAlignment alignment, final LiftedRecord mate)
    {
        int closestDistance = Integer.MAX_VALUE;
        for(LiftedAlignment mateAlignment : placements(mate.liftedAlignments()))
        {
            closestDistance = Math.min(closestDistance, alignment.alignedBlockDistance(mateAlignment));
        }
        return closestDistance;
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
                if(clipped.key().locus().equals(junction.key().locus())
                        && clipped.cigarHasSoftClip()
                        && !clipped.cigarHasN())
                {
                    return junction;
                }
            }
        }
        return null;
    }

    static int randomSeed(final String readName)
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
            return List.of(choose(mapQuality, alignments, seed, null).alignment());
        }

        List<LiftedAlignment> options = new ArrayList<>();
        Set<AlignmentKey> keys = new HashSet<>();
        for(LiftedAlignment placement : placements(alignments))
        {
            Integer genomicScore = placement.genomicScore();
            if(genomicScore != null && genomicScore >= PRIMARY_AS_UNMAP_THRESHOLD && keys.add(placement.key()))
            {
                options.add(placement);
            }
        }
        if(!options.isEmpty())
        {
            return options;
        }

        for(LiftedAlignment placement : placements(alignments))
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

    private static List<LiftedAlignment> dropOtherMerges(final List<LiftedAlignment> alignments, final LiftedAlignment primary)
    {
        List<LiftedAlignment> revised = new ArrayList<>(alignments.size());
        for(LiftedAlignment alignment : alignments)
        {
            if(alignment != primary && alignment.hasSupplementaryMerge())
            {
                revised.add(alignment.withDropped());
            }
            else
            {
                revised.add(alignment);
            }
        }
        return revised;
    }

    private static int countDistinctLoci(final List<LiftedAlignment> placements, final LiftedAlignment primary)
    {
        Map<String, List<int[]>> distinctSpans = new HashMap<>();
        distinctSpans.computeIfAbsent(primary.liftedPosition().Chromosome, k -> new ArrayList<>())
                .add(new int[] { primary.liftedPosition().Position, primary.alignedEnd() });

        for(LiftedAlignment placement : placements)
        {
            if(placement.overlaps(primary))
            {
                continue;
            }
            distinctSpans.computeIfAbsent(placement.liftedPosition().Chromosome, k -> new ArrayList<>())
                    .add(new int[] { placement.liftedPosition().Position, placement.alignedEnd() });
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

    static int primaryMapQuality(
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

    public record PairSelection(Selection first, Selection second)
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
