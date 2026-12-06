package com.hartwig.hmftools.tars.liftback.emit;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.ALIGNMENT_SCORE_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.MISMATCHES_AND_DELETIONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NUM_MUTATONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.SUPPLEMENTARY_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.XA_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.XS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.getRequiredSamTag;
import static com.hartwig.hmftools.common.sequencing.UltimaBamUtils.ULTIMA_T0_TAG;
import static com.hartwig.hmftools.common.sequencing.UltimaBamUtils.ULTIMA_TP_TAG;
import static com.hartwig.hmftools.common.utils.Arrays.reverseArray;
import static com.hartwig.hmftools.tars.common.TarsConstants.MIN_ALIGNMENT_SCORE;
import static com.hartwig.hmftools.tars.common.TarsConstants.TARS_LOGGER;

import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;
import java.util.function.Consumer;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.bam.SupplementaryReadData;
import com.hartwig.hmftools.common.codon.Nucleotides;
import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.tars.liftback.AlignmentKey;
import com.hartwig.hmftools.tars.liftback.ExcludedRegions;
import com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer;
import com.hartwig.hmftools.tars.liftback.LiftBackStats;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.merge.SpliceJunctions;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.Cigar;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.TextCigarCodec;

// Writes one mate's records with their lifted placements, see README Step 4.
//   - keeps the primary and each supplementary that is not absorbed or duplicated
//   - lifts or unmaps each kept record, then sets its SA tag and mate fields
public final class BamRecordEmitter
{
    private final SpliceJunctions mSpliceJunctions;
    private final GenomicAlignmentScorer mAlignmentScorer;
    @Nullable
    private final ExcludedRegions mExcludedRegions;
    private final LiftBackStats mStats;

    public BamRecordEmitter(
            final SpliceJunctions spliceJunctions, final GenomicAlignmentScorer alignmentScorer,
            @Nullable final ExcludedRegions excludedRegions)
    {
        mSpliceJunctions = spliceJunctions;
        mAlignmentScorer = alignmentScorer;
        mExcludedRegions = excludedRegions;
        mStats = new LiftBackStats();
    }

    public LiftBackStats stats() { return mStats; }

    public void emit(
            final List<SAMRecord> firstRecords, final List<LiftedRecord> firstLifted,
            final List<SAMRecord> secondRecords, final List<LiftedRecord> secondLifted, final Consumer<SAMRecord> consumer)
    {
        List<LiftedRecord> firstFinal = finaliseRecords(firstRecords, firstLifted);
        List<LiftedRecord> secondFinal = finaliseRecords(secondRecords, secondLifted);

        LiftedMatePair matePair = new LiftedMatePair(
                firstFinal.isEmpty() ? null : firstFinal.get(0), secondFinal.isEmpty() ? null : secondFinal.get(0));
        emitMate(firstRecords, firstFinal, matePair, consumer);
        emitMate(secondRecords, secondFinal, matePair, consumer);
    }

    private List<LiftedRecord> finaliseRecords(final List<SAMRecord> records, final List<LiftedRecord> liftedRecords)
    {
        List<LiftedRecord> finalRecords = new ArrayList<>(liftedRecords.size());
        for(int i = 0; i < records.size(); ++i)
        {
            finalRecords.add(finaliseRecord(records.get(i), liftedRecords.get(i)));
        }
        return finalRecords;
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
                && mExcludedRegions.excludes(lifted.finalChromosome(), lifted.finalPos(), lifted.chosenAlignment().alignedEnd()))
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
        int alignmentScore = scored.chosenAlignment().genomicScore();
        if(alignmentScore < MIN_ALIGNMENT_SCORE)
        {
            if(isPrimary)
            {
                ++mStats.UnmappedLowAlignmentScore;
                TARS_LOGGER.trace("AS-floor unmap {}: AS={} < {}", record.getReadName(), alignmentScore, MIN_ALIGNMENT_SCORE);
            }
            return LiftedRecord.unmapped();
        }
        return annotateSpliceStrand(scored);
    }

    static boolean exceedsMappingCap(final SAMRecord record, final LiftedRecord lifted)
    {
        return record.getMappingQuality() == 0 && !record.hasAttribute(XA_ATTRIBUTE) && !lifted.chosenAlignment().fromTxContig();
    }

    private LiftedRecord scoreFinalAlignment(final SAMRecord record, final LiftedRecord lifted)
    {
        LiftedAlignment finalAlignment = lifted.chosenAlignment();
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
        return lifted.withChosenAlignment(finalAlignment);
    }

    private LiftedRecord annotateSpliceStrand(final LiftedRecord lifted)
    {
        if(!lifted.hasNCigar() || lifted.transcriptStrand() != null)
        {
            return lifted;
        }

        Orientation strand = mSpliceJunctions.spliceStrand(lifted.finalChromosome(), lifted.finalPos(), lifted.finalCigar());
        return strand != null ? lifted.withChosenAlignment(lifted.chosenAlignment().withTranscriptStrand(strand)) : lifted;
    }

    private static void emitMate(
            final List<SAMRecord> records, final List<LiftedRecord> liftedRecords,
            final LiftedMatePair matePair, final Consumer<SAMRecord> consumer)
    {
        if(records.isEmpty())
        {
            return;
        }

        boolean[] willEmit = computeWillEmit(records, liftedRecords, !liftedRecords.get(0).hasPlacement());

        for(int i = 0; i < records.size(); ++i)
        {
            if(!willEmit[i])
            {
                continue;
            }

            applyResultToRecord(records.get(i), liftedRecords.get(i));
        }

        for(int i = 0; i < records.size(); ++i)
        {
            if(willEmit[i])
            {
                writeRecord(records, willEmit, i, matePair, consumer);
            }
        }
    }

    private static boolean[] computeWillEmit(
            final List<SAMRecord> records, final List<LiftedRecord> liftedRecords, final boolean primaryUnmapped)
    {
        Set<AlignmentKey> emittedSupplementaries = new HashSet<>();
        boolean[] willEmit = new boolean[records.size()];
        for(int i = 0; i < records.size(); ++i)
        {
            willEmit[i] = !records.get(i).getSupplementaryAlignmentFlag()
                    || keepSupplementary(liftedRecords.get(i), primaryUnmapped, emittedSupplementaries);
        }
        return willEmit;
    }

    private static boolean keepSupplementary(
            final LiftedRecord result, final boolean primaryUnmapped, final Set<AlignmentKey> emittedSupplementaries)
    {
        if(primaryUnmapped || !result.hasPlacement())
        {
            return false;
        }
        return emittedSupplementaries.add(result.chosenAlignment().key());
    }

    static void applyResultToRecord(final SAMRecord record, final LiftedRecord result)
    {
        if(!result.hasPlacement())
        {
            if(!record.getReadUnmappedFlag())
            {
                LiftedMatePair.unmapRead(record);
            }
            return;
        }

        LiftedAlignment finalAlignment = result.chosenAlignment();
        Cigar liftedCigar = CigarUtils.normalize(TextCigarCodec.decode(result.finalCigar()));
        if(result.negativeStrand() != record.getReadNegativeStrandFlag())
        {
            record.setReadBases(Nucleotides.reverseComplementBases(record.getReadBases()));
            record.setBaseQualities(reverseArray(record.getBaseQualities()));
            byte[] tpValues = record.getByteArrayAttribute(ULTIMA_TP_TAG);
            if(tpValues != null)
            {
                record.setAttribute(ULTIMA_TP_TAG, reverseArray(tpValues));
            }
            String t0Values = record.getStringAttribute(ULTIMA_T0_TAG);
            if(t0Values != null)
            {
                record.setAttribute(ULTIMA_T0_TAG, new StringBuilder(t0Values).reverse().toString());
            }
        }

        record.setReferenceName(result.finalChromosome());
        record.setAlignmentStart(result.finalPos());
        record.setCigar(liftedCigar);
        record.setReadNegativeStrandFlag(result.negativeStrand());
        record.setMappingQuality(result.mapQuality());
        record.setAttribute(XA_ATTRIBUTE, xaTag(result));
        record.setAttribute(ALIGNMENT_SCORE_ATTRIBUTE, finalAlignment.genomicScore());
        record.setAttribute(NUM_MUTATONS_ATTRIBUTE, finalAlignment.numMismatches());
        record.setAttribute(MISMATCHES_AND_DELETIONS_ATTRIBUTE, null);
        record.setAttribute(XS_ATTRIBUTE, null);
        if(result.hasNCigar() && result.transcriptStrand() != null)
        {
            record.setAttribute(XS_ATTRIBUTE, result.transcriptStrand().asChar());
        }
    }

    @Nullable
    public static String xaTag(final LiftedRecord lifted)
    {
        LiftedAlignment chosen = lifted.chosenAlignment();
        Set<String> altEntries = new LinkedHashSet<>();

        for(int i = 0; i < lifted.liftedAlignments().size(); ++i)
        {
            LiftedAlignment alignment = lifted.liftedAlignments().get(i);
            if(i == lifted.chosenIndex() || alignment.overlaps(chosen))
            {
                continue;
            }
            altEntries.add(alignment.toXaEntry());
        }

        return altEntries.isEmpty() ? null : String.join("", altEntries);
    }

    private static void writeRecord(
            final List<SAMRecord> records, final boolean[] willEmit, final int recordIndex,
            final LiftedMatePair matePair, final Consumer<SAMRecord> consumer)
    {
        SAMRecord record = records.get(recordIndex);
        if(!record.getReadUnmappedFlag())
        {
            record.setAttribute(SUPPLEMENTARY_ATTRIBUTE, buildSaTag(records, willEmit, recordIndex));
        }
        matePair.patchMateFields(record);
        consumer.accept(record);
    }

    @Nullable
    static String buildSaTag(final List<SAMRecord> records, final boolean[] willEmit, final int recordIndex)
    {
        List<SupplementaryReadData> alignments = new ArrayList<>();
        for(int i = 0; i < records.size(); ++i)
        {
            if(i != recordIndex && willEmit[i])
            {
                alignments.add(SupplementaryReadData.createSupplementaryReadDataForRecord(records.get(i)));
            }
        }
        return alignments.isEmpty() ? null : SupplementaryReadData.alignmentsToSamTag(alignments);
    }
}
