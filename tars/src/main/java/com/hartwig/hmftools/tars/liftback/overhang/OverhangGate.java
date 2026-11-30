package com.hartwig.hmftools.tars.liftback.overhang;

import static com.hartwig.hmftools.common.sv.StartEndIterator.SE_END;
import static com.hartwig.hmftools.common.sv.StartEndIterator.SE_START;
import static com.hartwig.hmftools.common.utils.Arrays.reverseArray;
import static com.hartwig.hmftools.tars.common.TarsConstants.MAX_SHORT_OVERHANG_LENGTH;
import static com.hartwig.hmftools.tars.common.TarsConstants.MIN_OVERHANG_SCORE;
import static com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer.bestScoringPrefixLength;
import static com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer.referenceBases;
import static com.hartwig.hmftools.tars.liftback.GenomicAlignmentScorer.ungappedScore;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.regex.Pattern;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.codon.Nucleotides;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeInterface;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMRecord;

// Scores the short overhang at each end of a spliced alignment against the genome, see README Step 1.
//   - a weak overhang loses its junction: its bases are walked onto the genome from the inner exon, the rest soft clipped
public class OverhangGate
{
    private static final Pattern PLAIN_LEADING_OVERHANG = Pattern.compile("^(\\d+S)?\\d+M\\d+N\\d+M");
    private static final Pattern PLAIN_TRAILING_OVERHANG = Pattern.compile("\\d+M\\d+N\\d+M(\\d+S)?$");

    private final RefGenomeInterface mRefGenome;

    public OverhangGate(final RefGenomeInterface refGenome)
    {
        mRefGenome = refGenome;
    }

    public LiftedAlignment processOverhangGate(final LiftedAlignment alignment, final SAMRecord record)
    {
        if(!alignment.cigarHasN())
        {
            return alignment;
        }

        boolean multipleJunctions = alignment.alignedBlocks().size() > 2;
        byte[] readBases = alignment.forwardStrand() != record.getReadNegativeStrandFlag()
                ? record.getReadBases() : Nucleotides.reverseComplementBases(record.getReadBases());

        LiftedAlignment updatedAlignment = alignment;
        for(int se = SE_START; se <= SE_END; ++se)
        {
            Overhang overhang = findShortOverhang(updatedAlignment, se == SE_START);
            if(overhang == null)
            {
                continue;
            }

            // 1a: one junction, soft clip
            if(!multipleJunctions && overhang.softclipLength() > 0)
            {
                boolean keepJunction = overhangScore(updatedAlignment, overhang, readBases) > MIN_OVERHANG_SCORE;
                if(!keepJunction)
                {
                    updatedAlignment = dropJunction(updatedAlignment, overhang, readBases);
                }
            }

            // 1b: multiple junctions
            if(multipleJunctions)
            {
                int overhangScore = overhangScore(updatedAlignment, overhang, readBases);
                boolean keepJunction = overhangScore > 0 || intronicScore(updatedAlignment, overhang, readBases) <= overhangScore;
                if(!keepJunction)
                {
                    updatedAlignment = dropJunction(updatedAlignment, overhang, readBases);
                }
            }
        }

        // 1c: one junction, no soft clip
        return updatedAlignment;
    }

    @Nullable
    private static Overhang findShortOverhang(final LiftedAlignment alignment, final boolean leading)
    {
        List<BaseRegion> exons = alignment.alignedBlocks();
        if(exons.size() < 2)
        {
            return null;
        }

        BaseRegion overhang = leading ? exons.get(0) : exons.get(exons.size() - 1);
        BaseRegion innerExon = leading ? exons.get(1) : exons.get(exons.size() - 2);

        // TODO: short overhangs with indels are ignored
        boolean plainOverhang = (leading ? PLAIN_LEADING_OVERHANG : PLAIN_TRAILING_OVERHANG).matcher(alignment.liftedCigar()).find();
        if(overhang.baseLength() > MAX_SHORT_OVERHANG_LENGTH || !plainOverhang)
        {
            return null;
        }

        List<CigarElement> cigar = CigarUtils.cigarElementsFromStr(alignment.liftedCigar());
        int softclipLength = leading ? CigarUtils.leftSoftClipLength(cigar) : CigarUtils.rightSoftClipLength(cigar);
        return new Overhang(leading, softclipLength, overhang, innerExon);
    }

    private int overhangScore(final LiftedAlignment alignment, final Overhang overhang, final byte[] readBases)
    {
        byte[] overhangRef = referenceBases(
                mRefGenome, alignment.liftedPosition().Chromosome, overhang.region().start(), overhang.region().end());
        return ungappedScore(overhangBases(overhang, readBases), overhangRef);
    }

    private int intronicScore(final LiftedAlignment alignment, final Overhang overhang, final byte[] readBases)
    {
        int length = overhang.region().baseLength();
        int intronicStart = overhang.leading() ? overhang.innerExon().start() - length : overhang.innerExon().end() + 1;
        byte[] intronicRef = referenceBases(
                mRefGenome, alignment.liftedPosition().Chromosome, intronicStart, intronicStart + length - 1);
        return ungappedScore(overhangBases(overhang, readBases), intronicRef);
    }

    private static byte[] overhangBases(final Overhang overhang, final byte[] readBases)
    {
        int length = overhang.region().baseLength();
        int readStart = overhang.leading() ? overhang.softclipLength() : readBases.length - overhang.softclipLength() - length;
        return Arrays.copyOfRange(readBases, readStart, readStart + length);
    }

    private LiftedAlignment dropJunction(final LiftedAlignment alignment, final Overhang overhang, final byte[] readBases)
    {
        String chromosome = alignment.liftedPosition().Chromosome;
        int readThroughLength = overhang.softclipLength() + overhang.region().baseLength();

        // read bases and reference run outward from the inner exon, overhang first
        byte[] readThroughBases;
        byte[] intronRef;
        if(overhang.leading())
        {
            int innerExonStart = overhang.innerExon().start();
            readThroughBases = reverseArray(Arrays.copyOfRange(readBases, 0, readThroughLength));
            intronRef = reverseArray(referenceBases(mRefGenome, chromosome, innerExonStart - readThroughLength, innerExonStart - 1));
        }
        else
        {
            int innerExonEnd = overhang.innerExon().end();
            readThroughBases = Arrays.copyOfRange(readBases, readBases.length - readThroughLength, readBases.length);
            intronRef = referenceBases(mRefGenome, chromosome, innerExonEnd + 1, innerExonEnd + readThroughLength);
        }

        int alignedIntoIntron = bestScoringPrefixLength(readThroughBases, intronRef);
        int softclipLength = readThroughLength - alignedIntoIntron;

        List<CigarElement> cigar = CigarUtils.cigarElementsFromStr(alignment.liftedCigar());
        if(!overhang.leading())
        {
            Collections.reverse(cigar);
        }

        int innerExonIndex = overhang.softclipLength() > 0 ? 3 : 2;
        List<CigarElement> collapsed = new ArrayList<>();
        if(softclipLength > 0)
        {
            collapsed.add(new CigarElement(softclipLength, CigarOperator.S));
        }
        collapsed.add(new CigarElement(cigar.get(innerExonIndex).getLength() + alignedIntoIntron, CigarOperator.M));
        collapsed.addAll(cigar.subList(innerExonIndex + 1, cigar.size()));
        if(!overhang.leading())
        {
            Collections.reverse(collapsed);
        }

        int collapsedStart = overhang.leading() ? overhang.innerExon().start() - alignedIntoIntron : alignment.liftedPosition().Position;
        return alignment.withLiftedCigar(collapsedStart, CigarUtils.cigarElementsToStr(collapsed));
    }

    private record Overhang(boolean leading, int softclipLength, BaseRegion region, BaseRegion innerExon)
    {
    }
}
