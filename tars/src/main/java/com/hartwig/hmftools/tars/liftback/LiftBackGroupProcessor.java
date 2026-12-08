package com.hartwig.hmftools.tars.liftback;

import java.util.List;
import java.util.function.Consumer;

import com.hartwig.hmftools.common.bam.SamRecordUtils;
import com.hartwig.hmftools.tars.liftback.emit.BamRecordEmitter;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryAlignmentResolver;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryMerger;
import com.hartwig.hmftools.tars.liftback.overhang.OverhangGate;
import com.hartwig.hmftools.tars.liftback.select.AlignmentSelector;
import com.hartwig.hmftools.tars.liftback.translate.AlignmentLifter;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.SAMRecord;

// Process one read-name group; see README "What a read goes through"
//   - Step 0: lift each primary and supplementary to the genome (AlignmentLifter)
//   - Step 1: score short overhangs, collapse weak ones (OverhangGate)
//   - Step 2: merge supplementaries into splice candidates (SupplementaryAlignmentResolver)
//   - Step 3: choose both mates' placements together, then every record's alignment (AlignmentSelector)
//   - Step 4: unmap excluded, over-cap and AS < 30 records, set tags, then emit (BamRecordEmitter)
public class LiftBackGroupProcessor
{
    private final AlignmentLifter mAlignmentLifter;
    private final AlignmentSelector mAlignmentSelector;
    private final SupplementaryAlignmentResolver mSupplementaryResolver;
    private final OverhangGate mOverhangGate;
    private final BamRecordEmitter mBamRecordEmitter;
    private final LiftBackStats mStats;

    public LiftBackGroupProcessor(
            final AlignmentLifter alignmentLifter, final AlignmentSelector alignmentSelector,
            final SupplementaryMerger supplementaryMerger, final OverhangGate overhangGate,
            final GenomicAlignmentScorer alignmentScorer, @Nullable final ExcludedRegions excludedRegions)
    {
        mAlignmentLifter = alignmentLifter;
        mAlignmentSelector = alignmentSelector;
        mOverhangGate = overhangGate;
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

        // Step 0-2: build alignments
        List<LiftedRecord> firstInPairLiftedRecords = buildCandidateAlignments(
                records.stream().filter(SamRecordUtils::firstInPair).toList());
        List<LiftedRecord> secondInPairLiftedRecords = buildCandidateAlignments(
                records.stream().filter(SamRecordUtils::secondInPair).toList());

        // Step 3: choose the primaries, then each record's alignment
        mAlignmentSelector.chooseAlignments(firstInPairLiftedRecords, secondInPairLiftedRecords);

        // Step 4: unmap failed records, set tags and write
        mBamRecordEmitter.emit(firstInPairLiftedRecords, secondInPairLiftedRecords, consumer);
    }

    private List<LiftedRecord> buildCandidateAlignments(final List<SAMRecord> records)
    {
        // Step 0: lift the mate's primary and supplementaries to the genome
        List<LiftedRecord> liftedRecords = mAlignmentLifter.liftRecordsToGenomicCoords(records);

        // Step 1: score short overhangs against the genome, collapse weak ones
        mOverhangGate.collapseWeakOverhangs(liftedRecords);

        // Step 2: each primary placement tries its supplementaries; a merge becomes another placement
        mSupplementaryResolver.resolveSupplementaries(liftedRecords);
        return liftedRecords;
    }
}
