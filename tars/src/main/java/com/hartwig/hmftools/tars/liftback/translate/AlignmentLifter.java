package com.hartwig.hmftools.tars.liftback.translate;

import static com.hartwig.hmftools.common.bam.CigarUtils.dropZeroLengthAndMergeSameOps;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NUM_MUTATONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.XA_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.getRequiredSamTag;
import static com.hartwig.hmftools.tars.common.TarsConstants.TARS_LOGGER;

import java.util.ArrayList;
import java.util.Collections;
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
//   - finds the transcript at the alignment's position and soft clips any bases past its ends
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

        // soft clip bases aligned in the N spacer past the transcript's ends; null when the whole alignment is in the spacer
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
            }
            else
            {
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
            clippedCigar = softClipLeadingRefBases(cigar, basesBeforeStart);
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
            clippedCigar = softClipTrailingRefBases(clippedCigar, basesPastEnd);
            if(clippedCigar == null)
            {
                return null;
            }
        }

        return new ContigAlignment(start, clippedCigar);
    }

    // e.g. 6M1I80M with 8 -> 9S78M; 3M1D80M with 3 -> 3S80M
    @Nullable
    static Cigar softClipLeadingRefBases(final Cigar cigar, final int refBaseCount)
    {
        List<CigarElement> elements = cigar.getCigarElements();
        int existingLeadingSoftClip = CigarUtils.leftSoftClipLength(cigar);
        int index = existingLeadingSoftClip > 0 ? 1 : 0;

        int remainingRefBases = refBaseCount;
        int clippedReadBases = 0;
        List<CigarElement> tail = null;

        while(index < elements.size())
        {
            CigarElement element = elements.get(index);
            CigarOperator op = element.getOperator();

            if(!op.consumesReferenceBases())
            {
                if(op.consumesReadBases())
                {
                    clippedReadBases += element.getLength();
                }
                ++index;
            }
            else if(element.getLength() <= remainingRefBases)
            {
                remainingRefBases -= element.getLength();
                if(op.consumesReadBases())
                {
                    clippedReadBases += element.getLength();
                }
                ++index;

                if(remainingRefBases == 0)
                {
                    tail = new ArrayList<>(elements.subList(index, elements.size()));
                    break;
                }
            }
            else
            {
                if(op.consumesReadBases())
                {
                    clippedReadBases += remainingRefBases;
                }

                tail = new ArrayList<>();
                tail.add(new CigarElement(element.getLength() - remainingRefBases, op));
                tail.addAll(elements.subList(index + 1, elements.size()));
                remainingRefBases = 0;
                break;
            }
        }

        if(remainingRefBases > 0)
        {
            return null;
        }

        while(!tail.isEmpty() && (tail.get(0).getOperator() == CigarOperator.I || tail.get(0).getOperator() == CigarOperator.D))
        {
            CigarElement edgeIndel = tail.remove(0);
            if(edgeIndel.getOperator() == CigarOperator.I)
            {
                clippedReadBases += edgeIndel.getLength();
            }
        }

        if(tail.isEmpty() || tail.get(0).getOperator() != CigarOperator.M)
        {
            return null;
        }

        List<CigarElement> out = new ArrayList<>(tail.size() + 1);
        out.add(new CigarElement(existingLeadingSoftClip + clippedReadBases, CigarOperator.S));
        out.addAll(tail);
        return new Cigar(out);
    }

    // e.g. 40M1D4M with 5 -> 40M4S; 80M2I3M with 3 -> 80M5S
    @Nullable
    static Cigar softClipTrailingRefBases(final Cigar cigar, final int refBaseCount)
    {
        List<CigarElement> reversed = new ArrayList<>(cigar.getCigarElements());
        Collections.reverse(reversed);

        Cigar clipped = softClipLeadingRefBases(new Cigar(reversed), refBaseCount);
        if(clipped == null)
        {
            return null;
        }

        List<CigarElement> out = new ArrayList<>(clipped.getCigarElements());
        Collections.reverse(out);
        return new Cigar(out);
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

        // ignore already known N-spacer bad alignments in transcriptome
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
