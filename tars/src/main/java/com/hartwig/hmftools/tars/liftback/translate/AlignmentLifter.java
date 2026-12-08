package com.hartwig.hmftools.tars.liftback.translate;

import static com.hartwig.hmftools.common.bam.CigarUtils.clampLeadingReferenceToSoftClip;
import static com.hartwig.hmftools.common.bam.CigarUtils.clampTrailingReferenceToSoftClip;
import static com.hartwig.hmftools.common.bam.CigarUtils.dropZeroLengthAndMergeSameOps;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NUM_MUTATONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.XA_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.getRequiredSamTag;
import static com.hartwig.hmftools.tars.common.TarsConstants.TARS_LOGGER;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.tars.common.ContigEntry;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;
import com.hartwig.hmftools.tars.liftback.LiftedRecord;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.Cigar;
import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMRecord;

// Lifts a record's alignment and its XA alternates to the genome, see README Step 0.
//   - finds the transcript at the alignment's position and soft clips any overhang past its ends
//   - walks the CIGAR across the transcript's exons, turning the gaps between exons into N
public final class AlignmentLifter
{
    // transcripts per contig per end:
    //   "chr1_tx" -> { 2000: transcript A (1-2000), 4100: transcript B (2501-4100), ... }
    private final Map<String, TreeMap<Integer, ContigEntry>> mTranscriptsByContigAndEnd;

    public AlignmentLifter(final List<ContigEntry> entries)
    {
        mTranscriptsByContigAndEnd = new HashMap<>();
        for(ContigEntry entry : entries)
        {
            mTranscriptsByContigAndEnd.computeIfAbsent(entry.contigRegion().Chromosome, key -> new TreeMap<>())
                    .put(entry.contigRegion().end(), entry);
        }
    }

    public List<LiftedRecord> liftRecordsToGenomicCoords(final List<SAMRecord> records)
    {
        if(records.isEmpty())
        {
            return new ArrayList<>();
        }

        SAMRecord primary = records.get(0);
        if(primary.getSupplementaryAlignmentFlag())
        {
            throw new IllegalStateException(String.format(
                    "read %s: first record in group is a supplementary, expected the primary first", primary.getReadName()));
        }

        List<LiftedRecord> liftedRecords = new ArrayList<>();
        for(SAMRecord record : records)
        {
            liftedRecords.add(liftRecordToGenomicCoords(record));
        }
        return liftedRecords;
    }

    public LiftedRecord liftRecordToGenomicCoords(final SAMRecord record)
    {
        if(record.getReadUnmappedFlag())
        {
            return LiftedRecord.buildUnmappedRecord(record);
        }

        LiftedAlignment ownAlignment = liftAlignmentToGenomicCoords(
                record.getReferenceName(), record.getAlignmentStart(), record.getCigarString(),
                getRequiredSamTag(record, NUM_MUTATONS_ATTRIBUTE, SAMRecord::getIntegerAttribute),
                !record.getReadNegativeStrandFlag());

        if(ownAlignment == null)
        {
            logLiftFailure(record);
            return LiftedRecord.buildUnmappedRecord(record);
        }

        List<LiftedAlignment> alignments = new ArrayList<>();
        alignments.add(ownAlignment);

        // reuse liftAlignmentToGenomicCoords post parsing XA tag
        alignments.addAll(liftXaAlignments(record.getStringAttribute(XA_ATTRIBUTE)));
        return new LiftedRecord(record, record.getMappingQuality(), 0, alignments);
    }

    @Nullable
    public LiftedAlignment liftAlignmentToGenomicCoords(
            final String contig, final int pos, final String cigarStr, final int nm, final boolean forwardStrand)
    {
        if(!mTranscriptsByContigAndEnd.containsKey(contig))
        {
            return new LiftedAlignment(contig, pos, cigarStr, nm, false, forwardStrand, null);
        }

        ContigEntry transcript = findTranscript(contig, pos);

        // convert N-spacer bases to soft clips
        ContigAlignment contigAlignment = convertSpacerToSoftClip(transcript, pos, CigarUtils.cigarFromStr(cigarStr));
        if(contigAlignment == null)
        {
            return null;
        }

        // map the alignment start from transcriptome to genomic coordinates
        List<BaseRegion> exons = transcript.exonSpans();
        int exonIndex = 0;
        int basesIntoExon = contigAlignment.start() - transcript.contigRegion().start();
        while(basesIntoExon >= exons.get(exonIndex).baseLength())
        {
            basesIntoExon -= exons.get(exonIndex).baseLength();
            ++exonIndex;
        }
        int genomicStart = exons.get(exonIndex).start() + basesIntoExon;

        // walk transcriptome CIGAR along genomic space, adding an N for intron each time junction is crossed
        List<CigarElement> genomicElements = new ArrayList<>();
        int genomicPos = genomicStart;
        for(CigarElement element : contigAlignment.cigar().getCigarElements())
        {
            if(!element.getOperator().consumesReferenceBases())
            {
                genomicElements.add(element);
                continue;
            }

            int basesLeftInElement = element.getLength();
            while(basesLeftInElement > 0)
            {
                if(genomicPos > exons.get(exonIndex).end())
                {
                    ++exonIndex;
                    genomicElements.add(new CigarElement(exons.get(exonIndex).start() - genomicPos, CigarOperator.N));
                    genomicPos = exons.get(exonIndex).start();
                }

                int basesPlacedInExon = Math.min(basesLeftInElement, exons.get(exonIndex).end() - genomicPos + 1);
                genomicElements.add(new CigarElement(basesPlacedInExon, element.getOperator()));
                genomicPos += basesPlacedInExon;
                basesLeftInElement -= basesPlacedInExon;
            }
        }

        String genomicCigar = new Cigar(dropZeroLengthAndMergeSameOps(genomicElements)).toString();
        return new LiftedAlignment(
                transcript.chromosome(), genomicStart, genomicCigar, nm,
                true, forwardStrand, Orientation.fromByte((byte) transcript.strand()));
    }

    ContigEntry findTranscript(final String contig, final int contigPos)
    {
        // the transcript holding this position, or the next one when it falls in a spacer; past the last transcript, the last
        TreeMap<Integer, ContigEntry> transcriptsByEnd = mTranscriptsByContigAndEnd.get(contig);
        Map.Entry<Integer, ContigEntry> transcriptEntry = transcriptsByEnd.ceilingEntry(contigPos);
        return transcriptEntry != null ? transcriptEntry.getValue() : transcriptsByEnd.lastEntry().getValue();
    }

    @Nullable
    private static ContigAlignment convertSpacerToSoftClip(final ContigEntry transcript, final int pos, final Cigar cigar)
    {
        int start = pos;
        Cigar clippedCigar = cigar;

        int basesBeforeStart = transcript.contigRegion().start() - pos;
        if(basesBeforeStart > 0)
        {
            clippedCigar = clampLeadingReferenceToSoftClip(cigar, basesBeforeStart);
            if(clippedCigar == null)
            {
                return null;
            }

            // the alignment now starts at its first kept base
            start += cigar.getReferenceLength() - clippedCigar.getReferenceLength();
        }

        int basesPastEnd = start + clippedCigar.getReferenceLength() - 1 - transcript.contigRegion().end();
        if(basesPastEnd > 0)
        {
            clippedCigar = clampTrailingReferenceToSoftClip(clippedCigar, basesPastEnd);
            if(clippedCigar == null)
            {
                return null;
            }
        }

        return new ContigAlignment(start, clippedCigar);
    }

    public List<LiftedAlignment> liftXaAlignments(@Nullable final String xaTag)
    {
        List<LiftedAlignment> lifted = new ArrayList<>();
        if(xaTag == null)
        {
            return lifted;
        }

        for(String entry : xaTag.split(";"))
        {
            String[] fields = entry.split(",");
            if(fields.length != 4)
            {
                throw new IllegalStateException(String.format("malformed XA(%s) entry(%s)", xaTag, entry));
            }

            int signedPosition = Integer.parseInt(fields[1]);
            LiftedAlignment alignment = liftAlignmentToGenomicCoords(
                    fields[0], Math.abs(signedPosition), fields[2], Integer.parseInt(fields[3]), signedPosition >= 0);
            if(alignment != null)
            {
                lifted.add(alignment);
            }
        }

        return lifted;
    }

    private void logLiftFailure(final SAMRecord record)
    {
        String contig = record.getReferenceName();
        int pos = record.getAlignmentStart();
        ContigEntry transcript = findTranscript(contig, pos);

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

    private record ContigAlignment(int start, Cigar cigar)
    {
    }
}
