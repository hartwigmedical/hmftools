package com.hartwig.hmftools.tars.liftback;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.ALIGNMENT_SCORE_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.XA_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.getRequiredSamTag;
import static com.hartwig.hmftools.tars.common.TarsConstants.MIN_ALIGNMENT_SCORE;
import static com.hartwig.hmftools.tars.common.TarsConstants.TARS_LOGGER;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.function.Consumer;

import com.hartwig.hmftools.common.bam.SamRecordUtils;
import com.hartwig.hmftools.tars.liftback.emit.BamRecordEmitter;
import com.hartwig.hmftools.tars.liftback.emit.LiftedMatePair;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryAlignmentResolver;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryMerger;
import com.hartwig.hmftools.tars.liftback.overhang.OverhangGate;
import com.hartwig.hmftools.tars.liftback.select.AlignmentSelector;
import com.hartwig.hmftools.tars.liftback.translate.LiftedRecordBuilder;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.SAMRecord;

// Lifts one read-name group back to the genome, both mates together; see README "What a read goes through".
//   - Steps 0-1: lift each primary and supplementary, with the overhang gate (LiftedRecordBuilder, OverhangGate)
//   - Step 2: merge supplementaries into splice candidates (SupplementaryAlignmentResolver)
//   - Step 3: choose both mates' placements together (AlignmentSelector)
//   - Step 4: set every record's MAPQ; unmap excluded, over-cap and AS < 30 records, then emit (BamRecordEmitter)
public class LiftBackGroupProcessor
{
    private final LiftedRecordBuilder mLiftedRecordBuilder;
    private final AlignmentSelector mAlignmentSelector;
    private final SupplementaryAlignmentResolver mSupplementaryResolver;
    private final OverhangGate mOverhangGate;
    private final GenomicAlignmentScorer mAlignmentScorer;
    @Nullable
    private final ExcludedRegions mExcludedRegions;
    private final LiftBackStats mStats;

    public LiftBackGroupProcessor(
            final LiftedRecordBuilder liftedRecordBuilder, final AlignmentSelector alignmentSelector,
            final SupplementaryMerger supplementaryMerger, final OverhangGate overhangGate,
            final GenomicAlignmentScorer alignmentScorer, @Nullable final ExcludedRegions excludedRegions)
    {
        mLiftedRecordBuilder = liftedRecordBuilder;
        mAlignmentSelector = alignmentSelector;
        mOverhangGate = overhangGate;
        mAlignmentScorer = alignmentScorer;
        mStats = new LiftBackStats();
        mExcludedRegions = excludedRegions;
        mSupplementaryResolver = new SupplementaryAlignmentResolver(supplementaryMerger);
    }

    public LiftBackStats stats() { return mStats; }

    public void processNameGroup(final List<SAMRecord> records, final Consumer<SAMRecord> consumer)
    {
        mStats.RecordsSeen += records.size();

        List<SAMRecord> firstInPairRecords = records.stream().filter(SamRecordUtils::firstInPair).toList();
        List<SAMRecord> secondInPairRecords = records.stream().filter(SamRecordUtils::secondInPair).toList();

        // Steps 0-2: lift each mate's records to the genome, then add its supplementary merges
        LiftedRead firstRead = liftRead(firstInPairRecords);
        LiftedRead secondRead = liftRead(secondInPairRecords);

        // Step 3: choose both mates' primaries together when both are placed, else each mate's on its own
        AlignmentSelector.PairSelection pairSelection = chooseMatePair(firstRead, secondRead);
        AlignmentSelector.Selection firstSelection = choosePrimary(firstRead, pairSelection != null ? pairSelection.first() : null);
        AlignmentSelector.Selection secondSelection = choosePrimary(secondRead, pairSelection != null ? pairSelection.second() : null);

        // Step 4: set every record's alignment and MAPQ, unmap or drop the failed ones, then write both mates
        firstRead = finaliseRecords(firstRead, firstSelection);
        secondRead = finaliseRecords(secondRead, secondSelection);
        LiftedMatePair matePair = new LiftedMatePair(firstRead.liftedPrimary(), secondRead.liftedPrimary());
        BamRecordEmitter.emit(firstRead.records(), firstRead.liftedRecords(), matePair, consumer);
        BamRecordEmitter.emit(secondRead.records(), secondRead.liftedRecords(), matePair, consumer);
    }

    private LiftedRead liftRead(final List<SAMRecord> records)
    {
        if(records.isEmpty())
        {
            return LiftedRead.EMPTY;
        }

        SAMRecord primary = records.get(0);
        if(primary.getSupplementaryAlignmentFlag())
        {
            throw new IllegalStateException(String.format(
                    "read %s: first record in group is a supplementary, expected the primary first", primary.getReadName()));
        }

        // Steps 0-1: lift every record and its XA alternates, through the overhang gate
        List<LiftedRecord> liftedRecords = new ArrayList<>();
        for(SAMRecord record : records)
        {
            liftedRecords.add(mLiftedRecordBuilder.build(record, mOverhangGate));
        }

        if(!primary.getReadUnmappedFlag())
        {
            ++mStats.PrimariesSeen;
            if(!liftedRecords.get(0).hasPlacement())
            {
                ++mStats.LiftFailed;
            }
        }

        // Step 2: each primary placement tries its supplementaries; a merge becomes another placement
        LiftedRecord liftedPrimary = mSupplementaryResolver.addMergedAlignments(records, liftedRecords);

        // XA and merged placements have no AS; score them all on the genome before choosing
        if(AlignmentSelector.usesGenomicScore(liftedPrimary.liftedAlignments(), primary.getMappingQuality()))
        {
            liftedPrimary = liftedPrimary.withLiftedAlignments(mAlignmentScorer.scorePlacements(liftedPrimary.liftedAlignments(), primary));
        }
        liftedRecords.set(0, liftedPrimary);
        return new LiftedRead(records, liftedRecords);
    }

    @Nullable
    private AlignmentSelector.PairSelection chooseMatePair(final LiftedRead first, final LiftedRead second)
    {
        if(!first.hasPlacement() || !second.hasPlacement())
        {
            return null;
        }
        return mAlignmentSelector.chooseMatePair(
                first.primary(), first.liftedPrimary().liftedAlignments(),
                second.primary(), second.liftedPrimary().liftedAlignments());
    }

    @Nullable
    private AlignmentSelector.Selection choosePrimary(final LiftedRead read, @Nullable final AlignmentSelector.Selection pairSelection)
    {
        if(!read.hasPlacement())
        {
            return null;
        }
        if(pairSelection != null)
        {
            return pairSelection;
        }
        return mAlignmentSelector.choosePrimaryAlignment(read.primary(), read.liftedPrimary().liftedAlignments());
    }

    private LiftedRead finaliseRecords(final LiftedRead read, @Nullable final AlignmentSelector.Selection primarySelection)
    {
        // primary: the chosen alignment; supplementary: the chosen alignment's Step 2.1 pick
        Map<Integer, AlignmentSelector.Selection> selections = new HashMap<>();
        Set<Integer> absorbed = Set.of();
        if(primarySelection != null)
        {
            selections.putAll(primarySelection.alignment().supplementaryPicks());
            selections.put(0, primarySelection);
            absorbed = Set.copyOf(primarySelection.alignment().mergedSupplementaryIndices());
        }

        List<LiftedRecord> finalRecords = new ArrayList<>(read.liftedRecords());
        for(int i = 0; i < finalRecords.size(); ++i)
        {
            // merged into the chosen alignment; dropped
            if(absorbed.contains(i))
            {
                finalRecords.set(i, LiftedRecord.unmapped());
                continue;
            }

            SAMRecord record = read.records().get(i);
            LiftedRecord lifted = finalRecords.get(i);
            AlignmentSelector.Selection selection = selections.get(i);
            if(selection != null)
            {
                lifted = mAlignmentSelector.selectAlignment(record, lifted.liftedAlignments(), selection);
            }
            finalRecords.set(i, finaliseRecord(record, lifted));
        }

        return new LiftedRead(read.records(), finalRecords);
    }

    private LiftedRecord finaliseRecord(final SAMRecord record, final LiftedRecord lifted)
    {
        if(!lifted.hasPlacement())
        {
            return lifted;
        }

        // a failed record comes back unmapped; the emitter unmaps a failed primary and drops a failed supplementary
        boolean isPrimary = !record.getSupplementaryAlignmentFlag();
        if(mExcludedRegions != null
                && mExcludedRegions.excludes(lifted.finalChromosome(), lifted.finalPos(), lifted.primaryAlignment().alignedEnd()))
        {
            if(isPrimary)
            {
                ++mStats.UnmappedExcludedRegion;
            }
            return LiftedRecord.unmapped();
        }
        if(exceedsMappingCap(record, lifted))
        {
            if(isPrimary)
            {
                ++mStats.UnmappedOverCap;
                TARS_LOGGER.trace(
                        "over-cap unmap {}: {}:{} inputMapQuality=0, no XA",
                        record.getReadName(), record.getReferenceName(), record.getAlignmentStart());
            }
            return LiftedRecord.unmapped();
        }

        LiftedRecord scored = scoreFinalAlignment(record, lifted);
        int alignmentScore = scored.primaryAlignment().genomicScore();
        if(alignmentScore < MIN_ALIGNMENT_SCORE)
        {
            if(isPrimary)
            {
                ++mStats.UnmappedLowAlignmentScore;
                TARS_LOGGER.trace("AS-floor unmap {}: AS={} < {}", record.getReadName(), alignmentScore, MIN_ALIGNMENT_SCORE);
            }
            return LiftedRecord.unmapped();
        }
        return mSupplementaryResolver.annotateSpliceStrand(scored);
    }

    private LiftedRecord scoreFinalAlignment(final SAMRecord record, final LiftedRecord lifted)
    {
        LiftedAlignment finalAlignment = lifted.primaryAlignment();
        boolean rescore = GenomicAlignmentScorer.requiresRescore(record, lifted);
        if(finalAlignment.genomicScore() == null)
        {
            int alignmentScore;
            if(rescore)
            {
                alignmentScore = mAlignmentScorer.scoreRecord(finalAlignment, record);
            }
            else
            {
                alignmentScore = getRequiredSamTag(record, ALIGNMENT_SCORE_ATTRIBUTE, SAMRecord::getIntegerAttribute);
            }
            finalAlignment = finalAlignment.withGenomicScore(alignmentScore);
        }
        if(rescore)
        {
            finalAlignment = finalAlignment.withNumMismatches(mAlignmentScorer.editDistance(finalAlignment, record));
        }
        return lifted.withPrimaryAlignment(finalAlignment);
    }

    static boolean exceedsMappingCap(final SAMRecord record, final LiftedRecord lifted)
    {
        return record.getMappingQuality() == 0 && !record.hasAttribute(XA_ATTRIBUTE) && !lifted.primaryAlignment().fromTxContig();
    }

    private record LiftedRead(List<SAMRecord> records, List<LiftedRecord> liftedRecords)
    {
        private static final LiftedRead EMPTY = new LiftedRead(List.of(), List.of());

        private LiftedRead
        {
            records = List.copyOf(records);
            liftedRecords = List.copyOf(liftedRecords);
        }

        SAMRecord primary()
        {
            return records.get(0);
        }

        @Nullable
        LiftedRecord liftedPrimary()
        {
            return liftedRecords.isEmpty() ? null : liftedRecords.get(0);
        }

        boolean hasPlacement()
        {
            return liftedPrimary() != null && liftedPrimary().hasPlacement();
        }
    }
}
