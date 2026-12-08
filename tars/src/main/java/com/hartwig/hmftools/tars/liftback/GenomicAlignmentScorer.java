package com.hartwig.hmftools.tars.liftback;

import static java.lang.String.format;

import static com.hartwig.hmftools.common.bam.CigarUtils.mergeAdjacentSameOp;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.readToString;
import static com.hartwig.hmftools.tars.common.TarsConstants.GAP_EXTEND;
import static com.hartwig.hmftools.tars.common.TarsConstants.GAP_OPEN;
import static com.hartwig.hmftools.tars.common.TarsConstants.MATCH;
import static com.hartwig.hmftools.tars.common.TarsConstants.MISMATCH;

import static htsjdk.samtools.util.SequenceUtil.basesEqual;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeInterface;

import htsjdk.samtools.Cigar;
import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMRecord;

// Scores lifted placements against the genome with bwa-mem2 scoring, to choose the primary and set the AS tag, see README Step 3.
public class GenomicAlignmentScorer
{
    private final RefGenomeInterface mRefGenome;

    public GenomicAlignmentScorer(final RefGenomeInterface refGenome)
    {
        mRefGenome = refGenome;
    }

    public List<LiftedAlignment> scoreAlignments(final List<LiftedAlignment> alignments, final SAMRecord record)
    {
        ReadBases readBases = new ReadBases(record.getReadBases());

        List<LiftedAlignment> scored = new ArrayList<>(alignments.size());
        for(LiftedAlignment alignment : alignments)
        {
            scored.add(alignment.withGenomicScore(scoreAlignment(alignment, record, readBases)));
        }
        return scored;
    }

    private int scoreAlignment(final LiftedAlignment alignment, final SAMRecord record, final ReadBases readBases)
    {
        boolean sameStrandAsRecord = alignment.forwardStrand() != record.getReadNegativeStrandFlag();
        byte[] alignmentBases = sameStrandAsRecord ? readBases.getBases() : readBases.getReverseComplement();
        Cigar cigar = CigarUtils.cigarFromStr(alignment.liftedCigar());

        if(cigar.getReadLength() > alignmentBases.length)
        {
            throw new IllegalStateException(format(
                    "read(%s) alignment(%s:%d %s) cigarReadLength(%d) exceeds readLength(%d)",
                    readToString(record), alignment.liftedPosition().Chromosome, alignment.liftedPosition().Position,
                    alignment.liftedCigar(), cigar.getReadLength(), alignmentBases.length));
        }

        return genomicAlignmentScore(
                mRefGenome, alignment.liftedPosition().Chromosome, alignment.liftedPosition().Position, cigar, alignmentBases);
    }

    public int editDistance(final LiftedAlignment alignment, final SAMRecord record)
    {
        boolean sameStrandAsRecord = alignment.forwardStrand() != record.getReadNegativeStrandFlag();
        ReadBases readBases = new ReadBases(record.getReadBases());
        byte[] alignmentBases = sameStrandAsRecord ? readBases.getBases() : readBases.getReverseComplement();
        return editDistance(
                mRefGenome, alignment.liftedPosition().Chromosome, alignment.liftedPosition().Position,
                CigarUtils.cigarFromStr(alignment.liftedCigar()), alignmentBases);
    }

    // not htsjdk calculateSamNmTag: that needs ref bases across introns, this fetches only the aligned blocks
    public static int editDistance(
            final RefGenomeInterface refGenome, final String chromosome, final int alignmentStart, final Cigar cigar,
            final byte[] readBases)
    {
        int refPos = alignmentStart;
        int readIndex = 0;
        int editDistance = 0;
        for(CigarElement element : cigar.getCigarElements())
        {
            int length = element.getLength();
            switch(element.getOperator())
            {
                case M:
                case EQ:
                case X:
                    byte[] refBases = referenceBases(refGenome, chromosome, refPos, refPos + length - 1);
                    for(int i = 0; i < length; ++i)
                    {
                        if(!basesEqual(readBases[readIndex + i], refBases[i]))
                        {
                            ++editDistance;
                        }
                    }
                    refPos += length;
                    readIndex += length;
                    break;
                case I:
                    editDistance += length;
                    readIndex += length;
                    break;
                case D:
                    editDistance += length;
                    refPos += length;
                    break;
                case N:
                    refPos += length;
                    break;
                case S:
                    readIndex += length;
                    break;
                default:
                    break;
            }
        }
        return editDistance;
    }

    public static int genomicAlignmentScore(
            final RefGenomeInterface refGenome, final String chromosome, final int alignmentStart, final Cigar cigar,
            final byte[] readBases)
    {
        int totalScore = 0;
        int queryPos = 0;
        int refPos = alignmentStart;

        for(CigarElement element : cigar.getCigarElements())
        {
            int length = element.getLength();
            switch(element.getOperator())
            {
                case M:
                case EQ:
                case X:
                    byte[] ref = referenceBases(refGenome, chromosome, refPos, refPos + length - 1);
                    for(int i = 0; i < length; ++i)
                    {
                        totalScore += alignedBaseScore(readBases[queryPos + i], ref[i]);
                    }
                    queryPos += length;
                    refPos += length;
                    break;

                case I:
                    totalScore += GAP_OPEN + (length - 1) * GAP_EXTEND;
                    queryPos += length;
                    break;

                case D:
                    totalScore += GAP_OPEN + (length - 1) * GAP_EXTEND;
                    refPos += length;
                    break;

                case N:
                    refPos += length;
                    break;

                case S:
                    queryPos += length;
                    break;

                default:
                    break;
            }
        }

        return totalScore;
    }

    public static byte[] referenceBases(
            final RefGenomeInterface refGenome, final String chromosome, final int posStart, final int posEnd)
    {
        int chromosomeLength = refGenome.getChromosomeLength(chromosome);
        if(posStart < 1 || posEnd < posStart || posEnd > chromosomeLength)
        {
            throw new IllegalStateException(format(
                    "ref bases window(%s:%d-%d) invalid for chromosomeLength(%d)", chromosome, posStart, posEnd, chromosomeLength));
        }

        return refGenome.getBases(chromosome, posStart, posEnd);
    }

    private static int alignedBaseScore(final byte readBase, final byte refBase)
    {
        return basesEqual(readBase, refBase) ? MATCH : MISMATCH;
    }

    public int scoreRecord(final LiftedAlignment alignment, final SAMRecord record)
    {
        return scoreAlignment(alignment, record, new ReadBases(record.getReadBases()));
    }

    public static boolean requiresRescore(final LiftedRecord lifted)
    {
        return lifted.chosenIndex() != 0 || lifted.chosenAlignment().fromTxContig()
                || requiresRescore(lifted.record(), lifted.chosenAlignment());
    }

    public static boolean requiresRescore(final SAMRecord record, final LiftedAlignment alignment)
    {
        List<CigarElement> liftedOps = new ArrayList<>();
        for(CigarElement element : CigarUtils.cigarElementsFromStr(alignment.liftedCigar()))
        {
            if(element.getOperator() != CigarOperator.N)
            {
                liftedOps.add(element);
            }
        }

        List<CigarElement> inputOps = new ArrayList<>(record.getCigar().getCigarElements());
        boolean strandFlipped = record.getReadNegativeStrandFlag() == alignment.forwardStrand();
        if(strandFlipped)
        {
            Collections.reverse(inputOps);
        }

        return !mergeAdjacentSameOp(liftedOps).equals(mergeAdjacentSameOp(inputOps));
    }

    public static int ungappedScore(final byte[] read, final byte[] ref)
    {
        int total = 0;
        int length = read.length;
        for(int i = 0; i < length; ++i)
        {
            total += alignedBaseScore(read[i], ref[i]);
        }
        return total;
    }

    public static int bestScoringPrefixLength(final byte[] read, final byte[] ref)
    {
        int length = read.length;
        int score = 0;
        int bestScore = 0;
        int bestLength = 0;
        for(int i = 0; i < length; ++i)
        {
            score += alignedBaseScore(read[i], ref[i]);
            if(score >= bestScore && score > 0)
            {
                bestScore = score;
                bestLength = i + 1;
            }
        }
        return bestLength;
    }
}
