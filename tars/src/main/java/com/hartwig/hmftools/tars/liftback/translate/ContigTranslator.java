package com.hartwig.hmftools.tars.liftback.translate;

import static com.hartwig.hmftools.common.bam.CigarUtils.clampLeadingReferenceToSoftClip;
import static com.hartwig.hmftools.common.bam.CigarUtils.clampTrailingReferenceToSoftClip;
import static com.hartwig.hmftools.common.bam.CigarUtils.isMatchOrEqualOp;
import static com.hartwig.hmftools.common.bam.CigarUtils.normalize;
import static com.hartwig.hmftools.tars.common.TarsConstants.MAX_MERGED_DELETION_BP;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.tars.common.ContigEntry;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.Cigar;
import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;

// Lifts an alignment on a transcript contig (chrN_tx) to the genome, see README Step 0.
//   - finds the transcript at the alignment's position and soft clips any overhang past its ends
//   - walks the CIGAR across the transcript's exons, turning the gaps between exons into N
public final class ContigTranslator
{
    private final Map<String, List<ContigEntry>> mTranscriptsByContig;

    public ContigTranslator(final List<ContigEntry> entries)
    {
        mTranscriptsByContig = new HashMap<>();
        for(ContigEntry entry : entries)
        {
            mTranscriptsByContig.computeIfAbsent(entry.contigRegion().Chromosome, key -> new ArrayList<>()).add(entry);
        }
        for(List<ContigEntry> transcripts : mTranscriptsByContig.values())
        {
            transcripts.sort(Comparator.comparingInt(entry -> entry.contigRegion().start()));
        }
    }

    @Nullable
    public LiftedAlignment liftAlignment(
            final String contig, final int pos, final String cigarStr, final int nm, final boolean forwardStrand)
    {
        if(!mTranscriptsByContig.containsKey(contig))
        {
            return new LiftedAlignment(contig, pos, cigarStr, nm, false, forwardStrand, null);
        }

        ContigEntry transcript = findTranscript(contig, pos);
        Translation translated = translate(transcript, pos, CigarUtils.cigarFromStr(cigarStr));
        if(translated == null)
        {
            return null;
        }

        String genomicCigar = new Cigar(mergeDeletionsIntoSplice(translated.genomicCigar().getCigarElements())).toString();
        return new LiftedAlignment(
                translated.chromosome(), translated.genomicStart(), genomicCigar, nm,
                true, forwardStrand, Orientation.fromByte((byte) transcript.strand()));
    }

    ContigEntry findTranscript(final String contig, final int contigPos)
    {
        List<ContigEntry> transcripts = mTranscriptsByContig.get(contig);
        int index = floorIndexByContigStart(transcripts, contigPos);
        ContigEntry transcript = transcripts.get(index);
        if(contigPos <= transcript.contigRegion().end())
        {
            return transcript;
        }

        if(index + 1 < transcripts.size())
        {
            ContigEntry next = transcripts.get(index + 1);
            int leadingOverhang = next.contigRegion().start() - contigPos;
            int trailingOverhang = contigPos - transcript.contigRegion().end();
            return leadingOverhang <= trailingOverhang ? next : transcript;
        }

        return transcript;
    }

    private static int floorIndexByContigStart(final List<ContigEntry> transcripts, final int contigPos)
    {
        int low = 0;
        int high = transcripts.size() - 1;
        int floor = 0;
        while(low <= high)
        {
            int mid = (low + high) >>> 1;
            if(transcripts.get(mid).contigRegion().start() <= contigPos)
            {
                floor = mid;
                low = mid + 1;
            }
            else
            {
                high = mid - 1;
            }
        }
        return floor;
    }

    @Nullable
    public static Translation translate(final ContigEntry transcript, final int contigPos, final Cigar contigCigar)
    {
        int clampedContigPos = contigPos;
        Cigar clampedCigar = contigCigar;

        if(contigPos < transcript.contigRegion().start())
        {
            clampedCigar = clampLeadingReferenceToSoftClip(contigCigar, transcript.contigRegion().start() - contigPos);
            if(clampedCigar == null)
            {
                return null;
            }

            clampedContigPos = contigPos + contigCigar.getReferenceLength() - clampedCigar.getReferenceLength();
        }

        int readEnd = clampedContigPos + clampedCigar.getReferenceLength() - 1;
        if(readEnd > transcript.contigRegion().end())
        {
            clampedCigar = clampTrailingReferenceToSoftClip(clampedCigar, readEnd - transcript.contigRegion().end());
            if(clampedCigar == null)
            {
                return null;
            }
        }

        List<BaseRegion> exons = transcript.exonSpans();
        int localPos = clampedContigPos - transcript.contigRegion().start() + 1;
        return walkCigarToGenome(transcript, exons, locateExon(exons, localPos), clampedCigar);
    }

    // localPos is a 1-based offset into the concatenated exons.
    private static ExonPosition locateExon(final List<BaseRegion> exons, final int localPos)
    {
        int exonIndex = 0;
        int exonLengthSoFar = 0;
        while(localPos > exonLengthSoFar + exons.get(exonIndex).baseLength())
        {
            exonLengthSoFar += exons.get(exonIndex).baseLength();
            ++exonIndex;
        }
        return new ExonPosition(exonIndex, exons.get(exonIndex).start() + (localPos - exonLengthSoFar - 1));
    }

    private static Translation walkCigarToGenome(
            final ContigEntry transcript, final List<BaseRegion> exons, final ExonPosition start, final Cigar cigar)
    {
        int exonIndex = start.exonIndex();
        int genomicPos = start.genomicPos();

        List<CigarElement> outElements = new ArrayList<>();

        for(CigarElement element : cigar.getCigarElements())
        {
            CigarOperator op = element.getOperator();
            int remaining = element.getLength();

            if(!op.consumesReferenceBases())
            {
                outElements.add(new CigarElement(remaining, op));
                continue;
            }

            while(remaining > 0)
            {
                BaseRegion exon = exons.get(exonIndex);

                if(genomicPos > exon.end())
                {
                    BaseRegion nextExon = exons.get(exonIndex + 1);
                    int intronStart = exon.end() + 1;
                    int intronEnd = nextExon.start() - 1;

                    if(intronEnd >= intronStart)
                    {
                        outElements.add(new CigarElement(intronEnd - intronStart + 1, CigarOperator.N));
                    }

                    ++exonIndex;
                    exon = nextExon;
                    genomicPos = exon.start();
                }

                int take = Math.min(remaining, exon.end() - genomicPos + 1);
                outElements.add(new CigarElement(take, op));
                genomicPos += take;
                remaining -= take;
            }
        }

        return new Translation(transcript.chromosome(), start.genomicPos(), new Cigar(normalize(outElements)));
    }

    static List<CigarElement> mergeDeletionsIntoSplice(final List<CigarElement> elements)
    {
        List<CigarElement> result = new ArrayList<>(elements.size());
        for(int i = 0; i < elements.size(); ++i)
        {
            CigarElement element = elements.get(i);

            if(element.getOperator() != CigarOperator.N)
            {
                result.add(element);
                continue;
            }

            int splicedLength = element.getLength();

            if(result.size() >= 2 && isAbsorbableDeletion(result.get(result.size() - 1))
                    && isMatchOrEqualOp(result.get(result.size() - 2).getOperator()))
            {
                splicedLength += result.remove(result.size() - 1).getLength();
            }

            int afterDeletions = i + 1;
            while(afterDeletions < elements.size() && isAbsorbableDeletion(elements.get(afterDeletions)))
            {
                ++afterDeletions;
            }

            if(afterDeletions > i + 1 && afterDeletions < elements.size()
                    && isMatchOrEqualOp(elements.get(afterDeletions).getOperator()))
            {
                while(i + 1 < afterDeletions)
                {
                    splicedLength += elements.get(++i).getLength();
                }
            }

            result.add(new CigarElement(splicedLength, CigarOperator.N));
        }
        return result;
    }

    private static boolean isAbsorbableDeletion(final CigarElement element)
    {
        return element.getOperator() == CigarOperator.D && element.getLength() <= MAX_MERGED_DELETION_BP;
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
            LiftedAlignment alignment = liftAlignment(
                    fields[0], Math.abs(signedPosition), fields[2], Integer.parseInt(fields[3]), signedPosition >= 0);
            if(alignment != null)
            {
                lifted.add(alignment);
            }
        }

        return lifted;
    }

    public record Translation(String chromosome, int genomicStart, Cigar genomicCigar)
    {
    }

    private record ExonPosition(int exonIndex, int genomicPos)
    {
    }
}
