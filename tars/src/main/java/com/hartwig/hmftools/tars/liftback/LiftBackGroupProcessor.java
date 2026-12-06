package com.hartwig.hmftools.tars.liftback;

import java.util.ArrayList;
import java.util.List;
import java.util.function.Consumer;

import com.hartwig.hmftools.common.bam.SamRecordUtils;
import com.hartwig.hmftools.tars.liftback.emit.BamRecordEmitter;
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
//   - Step 3: choose both mates' placements together, then every record's alignment and MAPQ (AlignmentSelector)
//   - Step 4: unmap excluded, over-cap and AS < 30 records, set tags, then emit (BamRecordEmitter)
public class LiftBackGroupProcessor
{
    private final LiftedRecordBuilder mLiftedRecordBuilder;
    private final AlignmentSelector mAlignmentSelector;
    private final SupplementaryAlignmentResolver mSupplementaryResolver;
    private final OverhangGate mOverhangGate;
    private final GenomicAlignmentScorer mAlignmentScorer;
    private final BamRecordEmitter mBamRecordEmitter;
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
        mSupplementaryResolver = new SupplementaryAlignmentResolver(supplementaryMerger);
        mBamRecordEmitter = new BamRecordEmitter(supplementaryMerger.spliceJunctions(), alignmentScorer, excludedRegions);
    }

    public LiftBackStats stats()
    {
        LiftBackStats stats = new LiftBackStats();
        stats.add(mStats);
        stats.add(mBamRecordEmitter.stats());
        return stats;
    }

    public void processNameGroup(final List<SAMRecord> records, final Consumer<SAMRecord> consumer)
    {
        mStats.RecordsSeen += records.size();

        List<SAMRecord> firstInPairRecords = records.stream().filter(SamRecordUtils::firstInPair).toList();
        List<SAMRecord> secondInPairRecords = records.stream().filter(SamRecordUtils::secondInPair).toList();

        // Steps 0-2: lift each mate's records to the genome, then add its supplementary merges
        List<LiftedRecord> firstLifted = liftRead(firstInPairRecords);
        List<LiftedRecord> secondLifted = liftRead(secondInPairRecords);

        // Step 3: choose both mates' primaries together, then every record's alignment and MAPQ
        AlignmentSelector.PairSelection primaries = mAlignmentSelector.chooseMatePair(
                firstInPairRecords, firstLifted, secondInPairRecords, secondLifted);
        List<LiftedRecord> firstChosen = mAlignmentSelector.selectAlignments(firstInPairRecords, firstLifted, primaries.first());
        List<LiftedRecord> secondChosen = mAlignmentSelector.selectAlignments(secondInPairRecords, secondLifted, primaries.second());

        // Step 4: unmap failed records, set tags and write both mates
        mBamRecordEmitter.emit(firstInPairRecords, firstChosen, secondInPairRecords, secondChosen, consumer);
    }

    private List<LiftedRecord> liftRead(final List<SAMRecord> records)
    {
        if(records.isEmpty())
        {
            return List.of();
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
        LiftedRecord liftedPrimary = mSupplementaryResolver.addMergedAlignments(liftedRecords, primary.getReadBases());

        // XA and merged placements have no AS; score them all on the genome before choosing
        if(AlignmentSelector.usesGenomicScore(liftedPrimary.liftedAlignments(), primary.getMappingQuality()))
        {
            liftedPrimary = liftedPrimary.withLiftedAlignments(mAlignmentScorer.scorePlacements(liftedPrimary.liftedAlignments(), primary));
        }
        liftedRecords.set(0, liftedPrimary);
        return List.copyOf(liftedRecords);
    }
}
