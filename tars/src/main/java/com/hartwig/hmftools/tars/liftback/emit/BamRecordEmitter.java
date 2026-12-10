package com.hartwig.hmftools.tars.liftback.emit;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.ALIGNMENT_SCORE_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.MATE_CIGAR_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.MISMATCHES_AND_DELETIONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_CHROMOSOME_INDEX;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_CHROMOSOME_NAME;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_CIGAR;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_POSITION;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NUM_MUTATONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.SUPPLEMENTARY_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.UNMAPP_COORDS_DELIM;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.UNMAP_ATTRIBUTE;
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

// Writes both mates' records with their chosen placements, see README Step 4.
//   - unmaps a record that is excluded, over-cap or has AS < 30
//   - keeps the primary and each supplementary that is placed, not a duplicate and has a mapped primary
//   - sets each kept record's position, XA, AS, NM and XS, then its SA and mate fields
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

    public void emit(final List<LiftedRecord> firstLifted, final List<LiftedRecord> secondLifted, final Consumer<SAMRecord> consumer)
    {
        List<LiftedRecord> firstRecords = checkUnmapRecords(firstLifted);
        List<LiftedRecord> secondRecords = checkUnmapRecords(secondLifted);

        emitRead(firstRecords, secondRecords.isEmpty() ? null : secondRecords.get(0), consumer);
        emitRead(secondRecords, firstRecords.isEmpty() ? null : firstRecords.get(0), consumer);
    }

    private List<LiftedRecord> checkUnmapRecords(final List<LiftedRecord> liftedRecords)
    {
        List<LiftedRecord> records = new ArrayList<>(liftedRecords.size());
        for(LiftedRecord lifted : liftedRecords)
        {
            records.add(checkUnmapRecord(lifted));
        }
        return records;
    }

    private LiftedRecord checkUnmapRecord(final LiftedRecord lifted)
    {
        SAMRecord record = lifted.record();
        boolean isPrimary = !record.getSupplementaryAlignmentFlag();
        if(isPrimary && !record.getReadUnmappedFlag())
        {
            ++mStats.MappedPrimaries;
            if(!lifted.hasPlacement())
            {
                ++mStats.LiftFailed;
            }
        }

        if(!lifted.hasPlacement())
        {
            return lifted;
        }

        // a failed record comes back unmapped; the emitter unmaps a failed primary and drops a failed supplementary
        if(mExcludedRegions != null
                && mExcludedRegions.excludes(lifted.chosenChromosome(), lifted.chosenPos(), lifted.chosenAlignment().alignedEnd()))
        {
            if(isPrimary)
            {
                ++mStats.UnmappedExcludedRegion;
            }
            return LiftedRecord.buildUnmappedRecord(record);
        }
        if(exceedsMappingCap(lifted))
        {
            if(isPrimary)
            {
                ++mStats.UnmappedOverCap;
                TARS_LOGGER.trace(
                        "over-cap unmap {}: {}:{} inputMapQuality=0, no XA",
                        record.getReadName(), record.getReferenceName(), record.getAlignmentStart());
            }
            return LiftedRecord.buildUnmappedRecord(record);
        }

        LiftedRecord scored = scoreChosenAlignment(lifted);
        int alignmentScore = scored.chosenAlignment().genomicScore();
        if(alignmentScore < MIN_ALIGNMENT_SCORE)
        {
            if(isPrimary)
            {
                ++mStats.UnmappedLowAlignmentScore;
                TARS_LOGGER.trace("AS-floor unmap {}: AS={} < {}", record.getReadName(), alignmentScore, MIN_ALIGNMENT_SCORE);
            }
            return LiftedRecord.buildUnmappedRecord(record);
        }
        return annotateSpliceStrand(scored);
    }

    static boolean exceedsMappingCap(final LiftedRecord lifted)
    {
        SAMRecord record = lifted.record();
        return record.getMappingQuality() == 0 && !record.hasAttribute(XA_ATTRIBUTE) && !lifted.chosenAlignment().fromTxContig();
    }

    private LiftedRecord scoreChosenAlignment(final LiftedRecord lifted)
    {
        SAMRecord record = lifted.record();
        LiftedAlignment chosenAlignment = lifted.chosenAlignment();
        boolean rescore = GenomicAlignmentScorer.requiresRescore(lifted);
        if(chosenAlignment.genomicScore() == null)
        {
            int alignmentScore;
            if(rescore)
            {
                alignmentScore = mAlignmentScorer.scoreRecord(chosenAlignment, record);
            }
            else
            {
                alignmentScore = getRequiredSamTag(record, ALIGNMENT_SCORE_ATTRIBUTE, SAMRecord::getIntegerAttribute);
            }
            chosenAlignment = chosenAlignment.withGenomicScore(alignmentScore);
        }
        if(rescore)
        {
            chosenAlignment = chosenAlignment.withNumMismatches(mAlignmentScorer.editDistance(chosenAlignment, record));
        }
        return lifted.withChosenAlignment(chosenAlignment);
    }

    private LiftedRecord annotateSpliceStrand(final LiftedRecord lifted)
    {
        if(!lifted.hasNCigar() || lifted.transcriptStrand() != null)
        {
            return lifted;
        }

        Orientation strand = mSpliceJunctions.spliceStrand(lifted.chosenChromosome(), lifted.chosenPos(), lifted.chosenCigar());
        return strand != null ? lifted.withChosenAlignment(lifted.chosenAlignment().withTranscriptStrand(strand)) : lifted;
    }

    private static void emitRead(
            final List<LiftedRecord> liftedRecords, @Nullable final LiftedRecord mate, final Consumer<SAMRecord> consumer)
    {
        if(liftedRecords.isEmpty())
        {
            return;
        }

        boolean[] willEmit = computeWillEmit(liftedRecords, !liftedRecords.get(0).hasPlacement());

        for(int i = 0; i < liftedRecords.size(); ++i)
        {
            if(!willEmit[i])
            {
                continue;
            }

            applyResultToRecord(liftedRecords.get(i));
        }

        for(int i = 0; i < liftedRecords.size(); ++i)
        {
            if(willEmit[i])
            {
                writeRecord(liftedRecords, willEmit, i, mate, consumer);
            }
        }
    }

    private static boolean[] computeWillEmit(final List<LiftedRecord> liftedRecords, final boolean primaryUnmapped)
    {
        Set<AlignmentKey> emittedSupplementaries = new HashSet<>();
        boolean[] willEmit = new boolean[liftedRecords.size()];
        for(int i = 0; i < liftedRecords.size(); ++i)
        {
            willEmit[i] = !liftedRecords.get(i).record().getSupplementaryAlignmentFlag()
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

    static void applyResultToRecord(final LiftedRecord result)
    {
        SAMRecord record = result.record();
        if(!result.hasPlacement())
        {
            if(!record.getReadUnmappedFlag())
            {
                unmapRead(record);
            }
            return;
        }

        LiftedAlignment chosenAlignment = result.chosenAlignment();
        Cigar liftedCigar = CigarUtils.dropZeroLengthAndMergeSameOps(TextCigarCodec.decode(result.chosenCigar()));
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

        record.setReferenceName(result.chosenChromosome());
        record.setAlignmentStart(result.chosenPos());
        record.setCigar(liftedCigar);
        record.setReadNegativeStrandFlag(result.negativeStrand());
        record.setMappingQuality(result.mapQuality());
        record.setAttribute(XA_ATTRIBUTE, xaTag(result));
        record.setAttribute(ALIGNMENT_SCORE_ATTRIBUTE, chosenAlignment.genomicScore());
        record.setAttribute(NUM_MUTATONS_ATTRIBUTE, chosenAlignment.numMismatches());
        record.setAttribute(MISMATCHES_AND_DELETIONS_ATTRIBUTE, null);
        record.setAttribute(XS_ATTRIBUTE, null);
        if(result.hasNCigar() && result.transcriptStrand() != null)
        {
            record.setAttribute(XS_ATTRIBUTE, result.transcriptStrand().asChar());
        }
    }

    static void unmapRead(final SAMRecord record)
    {
        String chromosome = record.getReferenceName().replaceAll(UNMAPP_COORDS_DELIM, "");
        record.setAttribute(UNMAP_ATTRIBUTE, chromosome + UNMAPP_COORDS_DELIM + record.getAlignmentStart());
        record.setReadUnmappedFlag(true);
        record.setMappingQuality(0);
        record.setProperPairFlag(false);
        record.setInferredInsertSize(0);
        record.setCigarString(NO_CIGAR);
        record.setAttribute(SUPPLEMENTARY_ATTRIBUTE, null);

        if(!record.getReadPairedFlag())
        {
            clearReadCoordinates(record);
        }
    }

    private static void clearReadCoordinates(final SAMRecord record)
    {
        record.setAlignmentStart(NO_POSITION);
        record.setReferenceIndex(NO_CHROMOSOME_INDEX);
        record.setReferenceName(NO_CHROMOSOME_NAME);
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
            final List<LiftedRecord> liftedRecords, final boolean[] willEmit, final int recordIndex,
            @Nullable final LiftedRecord mate, final Consumer<SAMRecord> consumer)
    {
        SAMRecord record = liftedRecords.get(recordIndex).record();
        if(!record.getReadUnmappedFlag())
        {
            record.setAttribute(SUPPLEMENTARY_ATTRIBUTE, buildSaTag(liftedRecords, willEmit, recordIndex));
        }
        patchMateFields(record, mate);
        consumer.accept(record);
    }

    @Nullable
    static String buildSaTag(final List<LiftedRecord> liftedRecords, final boolean[] willEmit, final int recordIndex)
    {
        List<SupplementaryReadData> alignments = new ArrayList<>();
        for(int i = 0; i < liftedRecords.size(); ++i)
        {
            if(i != recordIndex && willEmit[i])
            {
                alignments.add(SupplementaryReadData.createSupplementaryReadDataForRecord(liftedRecords.get(i).record()));
            }
        }
        return alignments.isEmpty() ? null : SupplementaryReadData.alignmentsToSamTag(alignments);
    }

    static void patchMateFields(final SAMRecord record, @Nullable final LiftedRecord mate)
    {
        if(!record.getReadPairedFlag())
        {
            return;
        }

        if(mate == null)
        {
            throw new IllegalStateException(String.format("read %s: paired read has no mate in its group", record.getReadName()));
        }

        if(!mate.hasPlacement())
        {
            applyUnmappedMate(record);
            return;
        }

        applyMappedMate(record, mate);
    }

    private static void applyUnmappedMate(final SAMRecord record)
    {
        record.setMateUnmappedFlag(true);
        record.setProperPairFlag(false);
        record.setInferredInsertSize(0);
        record.setAttribute(MATE_CIGAR_ATTRIBUTE, null);

        if(record.getReadUnmappedFlag())
        {
            clearReadCoordinates(record);
            clearMateCoordinates(record);
        }
        else
        {
            record.setMateReferenceName(record.getReferenceName());
            record.setMateAlignmentStart(record.getAlignmentStart());
        }
    }

    private static void clearMateCoordinates(final SAMRecord record)
    {
        record.setMateAlignmentStart(NO_POSITION);
        record.setMateReferenceIndex(NO_CHROMOSOME_INDEX);
        record.setMateReferenceName(NO_CHROMOSOME_NAME);
    }

    private static void applyMappedMate(final SAMRecord record, final LiftedRecord mate)
    {
        record.setMateUnmappedFlag(false);
        record.setMateReferenceName(mate.chosenChromosome());
        record.setMateAlignmentStart(mate.chosenPos());
        record.setMateNegativeStrandFlag(mate.negativeStrand());
        record.setAttribute(MATE_CIGAR_ATTRIBUTE, mate.chosenCigar());

        if(record.getReadUnmappedFlag())
        {
            record.setReferenceName(mate.chosenChromosome());
            record.setAlignmentStart(mate.chosenPos());
            record.setInferredInsertSize(0);
            record.setProperPairFlag(false);
            return;
        }

        if(!record.getReferenceName().equals(mate.chosenChromosome()))
        {
            record.setInferredInsertSize(0);
            record.setProperPairFlag(false);
            return;
        }

        record.setInferredInsertSize(computeInferredInsertSize(record, mate));
    }

    private static int computeInferredInsertSize(final SAMRecord record, final LiftedRecord mate)
    {
        int readFivePrime = record.getReadNegativeStrandFlag() ? record.getAlignmentEnd() : record.getAlignmentStart();
        int mateFivePrime = mate.negativeStrand() ? mate.chosenAlignment().alignedEnd() : mate.chosenPos();

        int adjustment = mateFivePrime >= readFivePrime ? 1 : -1;
        return mateFivePrime - readFivePrime + adjustment;
    }
}
