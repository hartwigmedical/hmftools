package com.hartwig.hmftools.common.bam.reader;

import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.function.BiFunction;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;
import htsjdk.samtools.cram.ref.CRAMReferenceSource;
import htsjdk.samtools.cram.ref.ReferenceSource;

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

    static final class Readers implements AutoCloseable
    {
        private final File mBamFile;
        private final ValidationStringency mValidationStringency;
        private final BiFunction<CRAMReferenceSource, SAMFileHeader, CRAMReferenceRegion> mRefGenomeRegionFactory;
        private final CRAMReferenceSource mReferenceSource;
        @Nullable
        private SamReader mSamReader;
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
            mReferenceSource = refGenomeFile == null
                    ? ReferenceSource.getDefaultCRAMReferenceSource()
                    : new CramRefGenomeSource(refGenomeFile);
        }

        SamReader samReader()
        {
            if(mSamReader == null)
            {
                mSamReader = SamReaderFactory.makeDefault()
                        .validationStringency(mValidationStringency)
                        .referenceSource(mReferenceSource)
                        .open(mBamFile);
            }
            return mSamReader;
        }

        CramContainerReader cramReader()
        {
            if(mCramReader == null)
            {
                mCramReader = new CramContainerReader(mBamFile, mReferenceSource, mValidationStringency, mRefGenomeRegionFactory);
            }
            return mCramReader;
        }

        BamRecordReader bamRecordReader()
        {
            if(mBamRecordReader == null)
            {
                SamReader samReader = samReader();
                mBamRecordReader = new BamRecordReader(
                        mBamFile, samReader.getFileHeader(), samReader.indexing().getIndex(), mValidationStringency);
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
            try
            {
                if(mSamReader != null)
                {
                    mSamReader.close();
                }
            }
            catch(IOException e)
            {
                throw new UncheckedIOException(e);
            }
            if(mCramReader != null)
            {
                mCramReader.close();
            }
            if(mReferenceSource instanceof CramRefGenomeSource refGenomeSource)
            {
                refGenomeSource.close();
            }
        }
    }
}
