package com.hartwig.hmftools.common.bam.reader;

import static java.lang.Math.min;

import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;

import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.cram.ref.CRAMReferenceSource;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import htsjdk.samtools.util.StringUtil;

// Supplies ref genome bases for CRAM decoding by reading only the requested region from the indexed FASTA.
// Purely a performance optimisation. htsjdk's ReferenceSource loads and caches whole contigs, which is slow and
// memory heavy with one instance per reader thread. Not thread safe, so each reader thread holds its own instance.
final class CramRefGenomeSource implements CRAMReferenceSource, AutoCloseable
{
    private final IndexedFastaSequenceFile mRefGenome;

    CramRefGenomeSource(File refGenomeFile)
    {
        try
        {
            mRefGenome = new IndexedFastaSequenceFile(refGenomeFile);
        }
        catch(IOException e)
        {
            throw new UncheckedIOException("failed to open ref genome: " + refGenomeFile, e);
        }
    }

    @Override
    public byte[] getReferenceBases(SAMSequenceRecord sequenceRecord, boolean tryNameVariants)
    {
        return getReferenceBasesByRegion(sequenceRecord, 0, sequenceRecord.getSequenceLength());
    }

    // Not an override on htsjdk 2.x, whose interface lacks this method. htsjdk 4.x calls it.
    public byte[] getReferenceBasesByRegion(SAMSequenceRecord sequenceRecord, int zeroBasedStart, int requestedRegionLength)
    {
        if(zeroBasedStart < 0 || zeroBasedStart >= sequenceRecord.getSequenceLength())
        {
            throw new IllegalArgumentException(
                    "region start " + zeroBasedStart + " outside " + sequenceRecord.getSequenceName());
        }
        long end = min((long) zeroBasedStart + requestedRegionLength, sequenceRecord.getSequenceLength());
        byte[] bases = mRefGenome.getSubsequenceAt(sequenceRecord.getSequenceName(), zeroBasedStart + 1L, end).getBases();
        for(int i = 0; i < bases.length; ++i)
        {
            bases[i] = StringUtil.toUpperCase(bases[i]);
        }
        return bases;
    }

    @Override
    public void close()
    {
        try
        {
            mRefGenome.close();
        }
        catch(IOException e)
        {
            throw new UncheckedIOException(e);
        }
    }
}
