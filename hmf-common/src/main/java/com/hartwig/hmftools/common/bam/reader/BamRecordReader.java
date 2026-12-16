package com.hartwig.hmftools.common.bam.reader;

import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.util.function.Consumer;

import htsjdk.samtools.BAMFileReader;
import htsjdk.samtools.BAMFileSpan;
import htsjdk.samtools.BAMIndex;
import htsjdk.samtools.DefaultSAMRecordFactory;
import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFormatException;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMUtils;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;

// Reads BAM records straight from the file's BGZF blocks, which is faster than htsjdk's reader. It still uses htsjdk's
// index to find the blocks, and htsjdk to build and validate each record, so the records are the same as htsjdk's.
final class BamRecordReader implements AutoCloseable
{
    private static final int BAM_MAGIC_SIZE = 4;
    private static final int FIXED_FIELDS_SIZE = 32;
    private static final int RECORD_PREFIX_SIZE = Integer.BYTES + FIXED_FIELDS_SIZE;

    private final SamReader mSamReader;
    private final BgzfReader mBgzfReader;
    private final SAMFileHeader mHeader;
    private final BAMIndex mIndex;
    private final ValidationStringency mValidationStringency;
    private final byte[] mRecordPrefix = new byte[RECORD_PREFIX_SIZE];
    private final ByteBuffer mRecordPrefixBuffer = ByteBuffer.wrap(mRecordPrefix).order(ByteOrder.LITTLE_ENDIAN);

    BamRecordReader(File bamFile, ValidationStringency validationStringency)
    {
        mSamReader = SamReaderFactory.makeDefault().validationStringency(validationStringency).open(bamFile);
        mBgzfReader = new BgzfReader(bamFile);
        mHeader = mSamReader.getFileHeader();
        mIndex = mSamReader.indexing().getIndex();
        mValidationStringency = validationStringency;
    }

    // Passes every record in the intervals' index chunks to the action, stopping after the last interval. The caller
    // picks records by start, which avoids htsjdk's overlap filter and its slow cigar decode.
    void readIntervalChunks(QueryInterval[] intervals, Consumer<SAMRecord> action)
    {
        BAMFileSpan span = BAMFileReader.getFileSpan(intervals, mIndex);
        long[] chunks = span != null ? span.toCoordinateArray() : null;
        if(chunks == null)
        {
            return;
        }

        QueryInterval lastInterval = intervals[intervals.length - 1];
        long recordNumber = 0;
        for(int i = 0; i < chunks.length; i += 2)
        {
            mBgzfReader.seek(chunks[i]);
            while(mBgzfReader.virtualOffset() < chunks[i + 1])
            {
                SAMRecord record = readRecord();
                ++recordNumber;
                validate(record, recordNumber);
                if(isAfter(record, lastInterval))
                {
                    return;
                }
                action.accept(record);
            }
        }
    }

    // Passes the unplaced unmapped records at the end of the BAM to the action. Starts at the last linear index bin, so
    // few mapped records are read first.
    void readUnmapped(Consumer<SAMRecord> action)
    {
        long startOfLastLinearBin = mIndex.getStartOfLastLinearBin();
        if(startOfLastLinearBin != -1)
        {
            mBgzfReader.seek(startOfLastLinearBin);
        }
        else
        {
            seekFirstRecord();
        }

        long recordNumber = 0;
        boolean isInUnmapped = false;
        while(!mBgzfReader.isAtEnd())
        {
            SAMRecord record = readRecord();
            ++recordNumber;
            validate(record, recordNumber);
            if(record.getReferenceIndex() == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX)
            {
                isInUnmapped = true;
                action.accept(record);
            }
            else if(isInUnmapped)
            {
                throw new IllegalStateException("BAM has a placed record after the unplaced unmapped records");
            }
        }
    }

    @Override
    public void close()
    {
        mBgzfReader.close();
        try
        {
            mSamReader.close();
        }
        catch(IOException e)
        {
            throw new UncheckedIOException(e);
        }
    }

    // Checks if the record sorts after the interval. An interval end of 0 or less means the end of the contig.
    private static boolean isAfter(SAMRecord record, QueryInterval interval)
    {
        int referenceIndex = record.getReferenceIndex();
        if(referenceIndex == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX || referenceIndex > interval.referenceIndex)
        {
            return true;
        }
        else
        {
            return referenceIndex == interval.referenceIndex && interval.end > 0 && record.getAlignmentStart() > interval.end;
        }
    }

    // Moves past the BAM header to the first record.
    private void seekFirstRecord()
    {
        mBgzfReader.seek(0);
        mBgzfReader.skipFully(BAM_MAGIC_SIZE);
        mBgzfReader.skipFully(readInt());
        int referenceCount = readInt();
        for(int i = 0; i < referenceCount; ++i)
        {
            mBgzfReader.skipFully(readInt() + Integer.BYTES);
        }
    }

    private int readInt()
    {
        mBgzfReader.readFully(mRecordPrefix, Integer.BYTES);
        return mRecordPrefixBuffer.getInt(0);
    }

    private SAMRecord readRecord()
    {
        mBgzfReader.readFully(mRecordPrefix, RECORD_PREFIX_SIZE);
        ByteBuffer prefix = mRecordPrefixBuffer;
        int recordSize = prefix.getInt(0);
        if(recordSize < FIXED_FIELDS_SIZE)
        {
            throw new SAMFormatException("Invalid record length: " + recordSize);
        }

        byte[] variableFields = new byte[recordSize - FIXED_FIELDS_SIZE];
        mBgzfReader.readFully(variableFields, variableFields.length);
        // htsjdk's BAM reader also calls setHeader here. That call only repeats the contig lookups the constructor did, so skip it.
        return DefaultSAMRecordFactory.getInstance().createBAMRecord(
                mHeader,
                prefix.getInt(4),
                prefix.getInt(8) + 1,
                (short) Byte.toUnsignedInt(prefix.get(12)),
                (short) Byte.toUnsignedInt(prefix.get(13)),
                Short.toUnsignedInt(prefix.getShort(14)),
                Short.toUnsignedInt(prefix.getShort(16)),
                Short.toUnsignedInt(prefix.getShort(18)),
                prefix.getInt(20),
                prefix.getInt(24),
                prefix.getInt(28) + 1,
                prefix.getInt(32),
                variableFields);
    }

    private void validate(SAMRecord record, long recordNumber)
    {
        record.setValidationStringency(mValidationStringency);
        if(mValidationStringency != ValidationStringency.SILENT)
        {
            SAMUtils.processValidationErrors(
                    record.isValid(mValidationStringency == ValidationStringency.STRICT), recordNumber, mValidationStringency);
        }
    }
}
