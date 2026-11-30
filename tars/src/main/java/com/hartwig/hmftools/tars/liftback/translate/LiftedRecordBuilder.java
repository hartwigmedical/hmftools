package com.hartwig.hmftools.tars.liftback.translate;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.NUM_MUTATONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.XA_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.getRequiredSamTag;
import static com.hartwig.hmftools.tars.common.TarsConstants.TARS_LOGGER;

import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

import com.hartwig.hmftools.tars.common.ContigEntry;
import com.hartwig.hmftools.tars.liftback.AlignmentKey;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.overhang.OverhangGate;

import htsjdk.samtools.SAMRecord;

// Lifts a record's primary alignment and its XA alternates to the genome, then runs the overhang gate, see README Steps 0-1.
public final class LiftedRecordBuilder
{
    private final ContigTranslator mTranslator;

    public LiftedRecordBuilder(final List<ContigEntry> entries)
    {
        mTranslator = new ContigTranslator(entries);
    }

    public LiftedRecord build(final SAMRecord record, final OverhangGate overhangGate)
    {
        if(record.getReadUnmappedFlag())
        {
            return LiftedRecord.unmapped();
        }

        LiftedAlignment primaryAlignment = mTranslator.liftAlignment(
                record.getReferenceName(), record.getAlignmentStart(), record.getCigarString(),
                getRequiredSamTag(record, NUM_MUTATONS_ATTRIBUTE, SAMRecord::getIntegerAttribute),
                !record.getReadNegativeStrandFlag());
        if(primaryAlignment == null)
        {
            logLiftFailure(record);
            return LiftedRecord.unmapped();
        }

        List<LiftedAlignment> xaAlignments = mTranslator.liftXaAlignments(record.getStringAttribute(XA_ATTRIBUTE));

        // XA alternates are compared with the gated primary; gate it first
        primaryAlignment = overhangGate.processOverhangGate(primaryAlignment, record);
        List<LiftedAlignment> alignments = new ArrayList<>(List.of(primaryAlignment));
        Set<AlignmentKey> keys = new HashSet<>(Set.of(primaryAlignment.key()));
        for(LiftedAlignment xaAlignment : xaAlignments)
        {
            LiftedAlignment updatedXaAlignment = overhangGate.processOverhangGate(xaAlignment, record);
            boolean lostAllJunctions = xaAlignment.cigarHasN() && !updatedXaAlignment.cigarHasN();
            if(updatedXaAlignment.key().equals(primaryAlignment.key()))
            {
                alignments.set(0, primaryAlignment.withRefAndTxAgree());
            }
            else if(!lostAllJunctions && keys.add(updatedXaAlignment.key()))
            {
                alignments.add(updatedXaAlignment);
            }
        }

        return new LiftedRecord(record.getMappingQuality(), 0, alignments);
    }

    private void logLiftFailure(final SAMRecord record)
    {
        String contig = record.getReferenceName();
        int pos = record.getAlignmentStart();
        ContigEntry transcript = mTranslator.findTranscript(contig, pos);

        if(pos < transcript.contigRegion().start() || pos > transcript.contigRegion().end())
        {
            return;
        }

        TARS_LOGGER.debug(
                "lift failed {}: {}:{}-{} {} - transcript {} [{}-{}] exons({})",
                record.getSupplementaryAlignmentFlag() ? "supp" : "primary", contig, pos,
                pos + record.getCigar().getReferenceLength() - 1, record.getCigarString(), transcript.transName(),
                transcript.contigRegion().start(), transcript.contigRegion().end(), transcript.exonSpans().size());
    }
}
