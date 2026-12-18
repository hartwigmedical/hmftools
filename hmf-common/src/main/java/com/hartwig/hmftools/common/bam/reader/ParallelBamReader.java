package com.hartwig.hmftools.common.bam.reader;

import static com.hartwig.hmftools.common.bam.reader.ReaderTasks.createBamTasks;
import static com.hartwig.hmftools.common.bam.reader.ReaderTasks.createCramTasks;

import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.UncheckedIOException;
import java.util.Arrays;
import java.util.List;
import java.util.function.BiFunction;

import com.hartwig.hmftools.common.bam.BamSlicer;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.CRAMCRAIIndexer;
import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SamFiles;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.cram.CRAIEntry;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;
import htsjdk.samtools.cram.ref.CRAMReferenceSource;
import htsjdk.samtools.util.FileExtensions;

// Generic, fast BAM/CRAM reader for parallel read.
// Splits reads of a coordinate-sorted BAM or CRAM into tasks that can run on any threads.
public class ParallelBamReader implements AutoCloseable
{
    private final File mBamFile;
    private final ThreadReaders mThreadReaders;
    private final SAMFileHeader mHeader;
    private final boolean mIsCram;
    private final ReaderTaskStrategy mTaskStrategy;
    @Nullable
    private List<CRAIEntry> mCraiEntries;
    @Nullable
    private Long mBamUnmappedSearchStartFileOffset;

    public ParallelBamReader(
            File bamFile, @Nullable File refGenomeFile, ValidationStringency validationStringency,
            // The CRAM reference region constructor differs between htsjdk 2.x and 4.x, so the caller builds it for its own version.
            BiFunction<CRAMReferenceSource, SAMFileHeader, CRAMReferenceRegion> refGenomeRegionFactory)
    {
        this(bamFile, refGenomeFile, validationStringency, refGenomeRegionFactory, ReaderTaskStrategy.DEFAULT);
    }

    public ParallelBamReader(
            File bamFile, @Nullable File refGenomeFile, ValidationStringency validationStringency,
            BiFunction<CRAMReferenceSource, SAMFileHeader, CRAMReferenceRegion> refGenomeRegionFactory, ReaderTaskStrategy taskStrategy)
    {
        mBamFile = bamFile;
        mTaskStrategy = taskStrategy;
        try(SamReader samReader = SamReaderFactory.makeDefault().validationStringency(validationStringency).open(bamFile))
        {
            mHeader = samReader.getFileHeader();
            mIsCram = samReader.type() == SamReader.Type.CRAM_TYPE;
        }
        catch(IOException e)
        {
            throw new UncheckedIOException("failed to open BAM: " + bamFile, e);
        }
        if(mHeader.getSortOrder() != SAMFileHeader.SortOrder.coordinate)
        {
            throw new IllegalArgumentException("BAM must be coordinate sorted: " + bamFile);
        }
        mThreadReaders = new ThreadReaders(bamFile, refGenomeFile, validationStringency, refGenomeRegionFactory);
    }

    public SAMFileHeader header() { return mHeader; }

    // Each record the request selects reaches the consumer once across all tasks.
    public List<ReaderTask> createTasks(ReaderRequest request)
    {
        QueryInterval[] intervals = BamSlicer.createIntervals(request.regions(), mHeader);
        if(intervals == null)
        {
            throw new IllegalArgumentException("region contig not in BAM header: " + mBamFile);
        }
        List<QueryInterval> optimisedIntervals = Arrays.asList(QueryInterval.optimizeIntervals(intervals));
        if(mIsCram)
        {
            return createCramTasks(
                    craiEntries(), mBamFile.length(), optimisedIntervals, mHeader.getSequenceDictionary(), request, mThreadReaders,
                    mTaskStrategy);
        }
        else
        {
            return createBamTasks(
                    optimisedIntervals, mHeader.getSequenceDictionary(), request, mThreadReaders, mTaskStrategy,
                    this::bamUnmappedSearchStartFileOffset, mBamFile.length());
        }
    }

    @Override
    public void close()
    {
        mThreadReaders.close();
    }

    private synchronized long bamUnmappedSearchStartFileOffset()
    {
        if(mBamUnmappedSearchStartFileOffset == null)
        {
            mBamUnmappedSearchStartFileOffset = mThreadReaders.get().bamRecordReader().unmappedSearchStart() >>> 16;
        }
        return mBamUnmappedSearchStartFileOffset;
    }

    private synchronized List<CRAIEntry> craiEntries()
    {
        if(mCraiEntries == null)
        {
            mCraiEntries = readCraiEntries();
        }
        return mCraiEntries;
    }

    private List<CRAIEntry> readCraiEntries()
    {
        File indexFile = SamFiles.findIndex(mBamFile);
        if(indexFile == null || !indexFile.getName().endsWith(FileExtensions.CRAM_INDEX))
        {
            throw new IllegalArgumentException("CRAM index must be a CRAI: " + mBamFile);
        }
        try(InputStream indexStream = new FileInputStream(indexFile))
        {
            return CRAMCRAIIndexer.readIndex(indexStream).getCRAIEntries();
        }
        catch(IOException e)
        {
            throw new UncheckedIOException("failed to read CRAM index: " + indexFile, e);
        }
    }
}
