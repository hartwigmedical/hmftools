package com.hartwig.hmftools.tars.liftback.emit;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.ALIGNMENT_SCORE_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.MISMATCHES_AND_DELETIONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NUM_MUTATONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.SUPPLEMENTARY_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.XA_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.XS_ATTRIBUTE;
import static com.hartwig.hmftools.common.sequencing.UltimaBamUtils.ULTIMA_T0_TAG;
import static com.hartwig.hmftools.common.sequencing.UltimaBamUtils.ULTIMA_TP_TAG;
import static com.hartwig.hmftools.common.utils.Arrays.reverseArray;

import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.function.Consumer;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.bam.SupplementaryReadData;
import com.hartwig.hmftools.common.codon.Nucleotides;
import com.hartwig.hmftools.tars.liftback.AlignmentKey;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.Cigar;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.TextCigarCodec;

// Writes one mate's records with their lifted placements, see README Step 4.
//   - keeps the primary and each supplementary that is not absorbed or duplicated
//   - lifts or unmaps each kept record, then sets its SA tag and mate fields
public final class BamRecordEmitter
{
    public static void emit(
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
        return emittedSupplementaries.add(result.primaryAlignment().key());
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

        LiftedAlignment finalAlignment = result.primaryAlignment();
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
        record.setMappingQuality(result.updatedMapQuality());
        record.setAttribute(XA_ATTRIBUTE, result.xaTag());
        if(finalAlignment.genomicScore() != null)
        {
            record.setAttribute(ALIGNMENT_SCORE_ATTRIBUTE, finalAlignment.genomicScore());
        }
        record.setAttribute(NUM_MUTATONS_ATTRIBUTE, finalAlignment.numMismatches());
        record.setAttribute(MISMATCHES_AND_DELETIONS_ATTRIBUTE, null);
        record.setAttribute(XS_ATTRIBUTE, null);
        if(result.hasNCigar() && result.transcriptStrand() != null)
        {
            record.setAttribute(XS_ATTRIBUTE, result.transcriptStrand().asChar());
        }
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
