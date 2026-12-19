package com.hartwig.hmftools.esvee.prep;

import static java.lang.String.format;

import com.hartwig.hmftools.common.bam.SamRecordUtils;

import htsjdk.samtools.SAMRecord;

public class ReadInfo
{
    public final String Chromosome;
    public final int PosStart;
    public final boolean FirstInPair;
    public final boolean Supplementary;

    public boolean Received;

    public ReadInfo(final String chromosome, final int posStart, final boolean firstInPair, final boolean supplementary)
    {
        Chromosome = chromosome;
        PosStart = posStart;
        FirstInPair = firstInPair;
        Supplementary = supplementary;
        Received = false;
    }

    public ReadInfo(final SAMRecord read)
    {
        Chromosome = read.getReferenceName();
        PosStart = read.getAlignmentStart();
        FirstInPair = SamRecordUtils.firstInPair(read);
        Supplementary = read.getSupplementaryAlignmentFlag();
        Received = true;
    }

    public boolean matches(final SAMRecord read)
    {
        return read.getReferenceName().equals(Chromosome) && read.getAlignmentStart() == PosStart
                && SamRecordUtils.firstInPair(read) == FirstInPair && read.getSupplementaryAlignmentFlag() == Supplementary;
    }

    public boolean matches(final ReadInfo readInfo)
    {
        return Chromosome.equals(readInfo.Chromosome) && readInfo.PosStart == PosStart
                && readInfo.FirstInPair == FirstInPair && readInfo.Supplementary == Supplementary;
    }

    public String toString()
    {
        return format("%s:%d %s-%c %s",
                Chromosome, PosStart, FirstInPair ? "R1" : "R2", Supplementary ? 'S' : 'P', Received ? "received" : "pending");
    }
}
