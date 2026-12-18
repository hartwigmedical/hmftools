package com.hartwig.hmftools.common.bam.reader;

import java.io.File;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.function.BiFunction;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;
import htsjdk.samtools.cram.ref.CRAMReferenceSource;

// Holds BAM/CRAM readers for each thread.
final class ThreadReaders implements AutoCloseable
{
    private final List<Readers> mAllReaders = Collections.synchronizedList(new ArrayList<>());
    private final ThreadLocal<Readers> mThreadLocalReaders;

    ThreadReaders(
            File bamFile, @Nullable File refGenomeFile, ValidationStringency validationStringency,
            BiFunction<CRAMReferenceSource, SAMFileHeader, CRAMReferenceRegion> refGenomeRegionFactory)
    {
        mThreadLocalReaders = ThreadLocal.withInitial(() ->
        {
            Readers readers = new Readers(bamFile, refGenomeFile, validationStringency, refGenomeRegionFactory);
            mAllReaders.add(readers);
            return readers;
        });
    }

    Readers get() { return mThreadLocalReaders.get(); }

    @Override
    public void close()
    {
        mAllReaders.forEach(Readers::close);
    }

    // One thread's readers. Each opens on first use, so reading a BAM never opens the ref genome.
    static final class Readers implements AutoCloseable
    {
        private final File mBamFile;
        private final ValidationStringency mValidationStringency;
        private final BiFunction<CRAMReferenceSource, SAMFileHeader, CRAMReferenceRegion> mRefGenomeRegionFactory;
        @Nullable
        private final File mRefGenomeFile;
        @Nullable
        private CramContainerReader mCramReader;
        @Nullable
        private BamRecordReader mBamRecordReader;

        private Readers(
                File bamFile, @Nullable File refGenomeFile, ValidationStringency validationStringency,
                BiFunction<CRAMReferenceSource, SAMFileHeader, CRAMReferenceRegion> refGenomeRegionFactory)
        {
            mBamFile = bamFile;
            mValidationStringency = validationStringency;
            mRefGenomeRegionFactory = refGenomeRegionFactory;
            mRefGenomeFile = refGenomeFile;
        }

        CramContainerReader cramReader()
        {
            if(mCramReader == null)
            {
                mCramReader = new CramContainerReader(mBamFile, mRefGenomeFile, mValidationStringency, mRefGenomeRegionFactory);
            }
            return mCramReader;
        }

        BamRecordReader bamRecordReader()
        {
            if(mBamRecordReader == null)
            {
                mBamRecordReader = new BamRecordReader(mBamFile, mValidationStringency);
            }
            return mBamRecordReader;
        }

        @Override
        public void close()
        {
            if(mBamRecordReader != null)
            {
                mBamRecordReader.close();
            }
            if(mCramReader != null)
            {
                mCramReader.close();
            }
        }
    }
}
