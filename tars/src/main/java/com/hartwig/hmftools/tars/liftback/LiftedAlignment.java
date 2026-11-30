package com.hartwig.hmftools.tars.liftback;

import static com.hartwig.hmftools.common.region.BaseRegion.positionsOverlap;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.region.BasePosition;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.tars.liftback.select.AlignmentSelector;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;

// One placement of a read on the genome after lift-back: its primary alignment, an XA alternate, or one with supplementaries merged in.
public record LiftedAlignment(
        BasePosition liftedPosition,
        String liftedCigar,
        int numMismatches,
        boolean fromTxContig,
        boolean forwardStrand,
        @Nullable Orientation transcriptStrand,
        List<Integer> mergedSupplementaryIndices,
        List<ChrBaseRegion> mergedSupplementaryIntrons,
        int mergedSupplementaryMapQuality,
        List<BaseRegion> alignedBlocks,
        @Nullable Integer genomicScore,
        boolean refAndTxAgree,
        Map<Integer, AlignmentSelector.Selection> supplementaryPicks)
{
    public LiftedAlignment
    {
        mergedSupplementaryIndices = List.copyOf(mergedSupplementaryIndices);
        mergedSupplementaryIntrons = List.copyOf(mergedSupplementaryIntrons);
        supplementaryPicks = Map.copyOf(supplementaryPicks);
    }

    public LiftedAlignment(
            final String liftedChromosome, final int liftedPos, final String liftedCigar, final int numMismatches,
            final boolean fromTxContig, final boolean forwardStrand, @Nullable final Orientation transcriptStrand)
    {
        this(
                new BasePosition(liftedChromosome, liftedPos), liftedCigar, numMismatches, fromTxContig, forwardStrand,
                transcriptStrand, Collections.emptyList(), Collections.emptyList(), -1,
                alignedBlocks(liftedPos, liftedCigar), null, false, Map.of());
    }

    public LiftedAlignment withLiftedCigar(final int liftedPos, final String liftedCigar)
    {
        return new LiftedAlignment(
                new BasePosition(liftedPosition.Chromosome, liftedPos), liftedCigar, numMismatches,
                fromTxContig, forwardStrand, transcriptStrand,
                mergedSupplementaryIndices, mergedSupplementaryIntrons, mergedSupplementaryMapQuality,
                alignedBlocks(liftedPos, liftedCigar), null, refAndTxAgree, supplementaryPicks);
    }

    private static List<BaseRegion> alignedBlocks(final int liftedPos, final String liftedCigar)
    {
        List<BaseRegion> blocks = new ArrayList<>();
        int referencePosition = liftedPos;
        int blockStart = -1;
        int blockEnd = -1;

        for(CigarElement element : CigarUtils.cigarFromStr(liftedCigar).getCigarElements())
        {
            CigarOperator operator = element.getOperator();
            if(operator == CigarOperator.N)
            {
                if(blockStart >= 0)
                {
                    blocks.add(new BaseRegion(blockStart, blockEnd));
                    blockStart = -1;
                }
                referencePosition += element.getLength();
            }
            else if(operator.consumesReferenceBases())
            {
                if(blockStart < 0)
                {
                    blockStart = referencePosition;
                }
                referencePosition += element.getLength();
                blockEnd = referencePosition - 1;
            }
        }
        if(blockStart >= 0)
        {
            blocks.add(new BaseRegion(blockStart, blockEnd));
        }
        return blocks;
    }

    public LiftedAlignment withSupplementaryMerge(
            final int liftedPos, final String liftedCigar, final List<Integer> mergedSupplementaryIndices,
            final List<ChrBaseRegion> mergedSupplementaryIntrons, final int mergedSupplementaryMapQuality,
            @Nullable final Orientation spliceStrand)
    {
        Orientation mergedTranscriptStrand = transcriptStrand != null ? transcriptStrand : spliceStrand;
        return new LiftedAlignment(
                new BasePosition(liftedPosition.Chromosome, liftedPos), liftedCigar, numMismatches,
                fromTxContig, forwardStrand, mergedTranscriptStrand,
                mergedSupplementaryIndices, mergedSupplementaryIntrons, mergedSupplementaryMapQuality,
                alignedBlocks(liftedPos, liftedCigar), null, refAndTxAgree, supplementaryPicks);
    }

    public LiftedAlignment withTranscriptStrand(final Orientation transcriptStrand)
    {
        return new LiftedAlignment(
                liftedPosition, liftedCigar, numMismatches, fromTxContig, forwardStrand, transcriptStrand,
                mergedSupplementaryIndices, mergedSupplementaryIntrons, mergedSupplementaryMapQuality,
                alignedBlocks, genomicScore, refAndTxAgree, supplementaryPicks);
    }

    public LiftedAlignment withNumMismatches(final int newNumMismatches)
    {
        return new LiftedAlignment(
                liftedPosition, liftedCigar, newNumMismatches, fromTxContig, forwardStrand, transcriptStrand,
                mergedSupplementaryIndices, mergedSupplementaryIntrons, mergedSupplementaryMapQuality,
                alignedBlocks, genomicScore, refAndTxAgree, supplementaryPicks);
    }

    public LiftedAlignment withGenomicScore(final int genomicScore)
    {
        return new LiftedAlignment(
                liftedPosition, liftedCigar, numMismatches, fromTxContig, forwardStrand, transcriptStrand,
                mergedSupplementaryIndices, mergedSupplementaryIntrons, mergedSupplementaryMapQuality,
                alignedBlocks, genomicScore, refAndTxAgree, supplementaryPicks);
    }

    public LiftedAlignment withRefAndTxAgree()
    {
        return new LiftedAlignment(
                liftedPosition, liftedCigar, numMismatches, fromTxContig, forwardStrand, transcriptStrand,
                mergedSupplementaryIndices, mergedSupplementaryIntrons, mergedSupplementaryMapQuality,
                alignedBlocks, genomicScore, true, supplementaryPicks);
    }

    public LiftedAlignment withSupplementaryPicks(final Map<Integer, AlignmentSelector.Selection> supplementaryPicks)
    {
        return new LiftedAlignment(
                liftedPosition, liftedCigar, numMismatches, fromTxContig, forwardStrand, transcriptStrand,
                mergedSupplementaryIndices, mergedSupplementaryIntrons, mergedSupplementaryMapQuality,
                alignedBlocks, genomicScore, refAndTxAgree, supplementaryPicks);
    }

    public boolean hasSupplementaryMerge()
    {
        return !mergedSupplementaryIndices.isEmpty();
    }

    public String toXaEntry()
    {
        return liftedPosition.Chromosome + ',' + (forwardStrand ? '+' : '-') + liftedPosition.Position + ','
                + liftedCigar + ',' + numMismatches + ';';
    }

    public AlignmentKey key()
    {
        return AlignmentKey.from(this);
    }

    public int alignedEnd()
    {
        return liftedPosition.Position + CigarUtils.calcCigarAlignedLength(liftedCigar) - 1;
    }

    public int alignedBlockDistance(final LiftedAlignment other)
    {
        if(!liftedPosition.Chromosome.equals(other.liftedPosition.Chromosome))
        {
            return Integer.MAX_VALUE;
        }

        int closest = Integer.MAX_VALUE;
        for(BaseRegion block : alignedBlocks)
        {
            for(BaseRegion otherBlock : other.alignedBlocks)
            {
                int distance;
                if(block.start() > otherBlock.end())
                {
                    distance = block.start() - otherBlock.end();
                }
                else if(otherBlock.start() > block.end())
                {
                    distance = otherBlock.start() - block.end();
                }
                else
                {
                    return 0;
                }
                closest = Math.min(closest, distance);
            }
        }
        return closest;
    }

    public boolean overlaps(final LiftedAlignment other)
    {
        if(!liftedPosition.Chromosome.equals(other.liftedPosition.Chromosome))
        {
            return false;
        }
        return positionsOverlap(liftedPosition.Position, alignedEnd(), other.liftedPosition.Position, other.alignedEnd());
    }

    public boolean cigarHasN()
    {
        return liftedCigar.indexOf('N') >= 0;
    }

    public boolean cigarHasSoftClip()
    {
        return liftedCigar.indexOf('S') >= 0;
    }
}
