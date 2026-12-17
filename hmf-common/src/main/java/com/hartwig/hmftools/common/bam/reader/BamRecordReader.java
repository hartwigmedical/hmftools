package com.hartwig.hmftools.common.bam.reader;

import static java.lang.String.format;

import static com.hartwig.hmftools.common.bam.reader.ReaderTasks.isStartInIntervals;

import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.util.List;
import java.util.OptionalLong;
import java.util.function.Consumer;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.BAMFileReader;
import htsjdk.samtools.BAMFileSpan;
import htsjdk.samtools.BAMIndex;
import htsjdk.samtools.DefaultSAMRecordFactory;
import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFlag;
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
    private static final int MAX_READ_NAME_LENGTH = 255;
    private static final int MAX_FLAGS = (1 << 12) - 1;
    private static final int VALIDATED_RECORD_COUNT = 4;
    private static final String PLACED_AFTER_UNMAPPED_ERROR = "BAM has a placed record after the unplaced unmapped records";

    private final SamReader mSamReader;
    private final BgzfReader mBgzfReader;
    private final SAMFileHeader mHeader;
    private final BAMIndex mIndex;
    private final ValidationStringency mValidationStringency;
    private final byte[] mScratch = new byte[RECORD_PREFIX_SIZE];
    private final ByteBuffer mScratchView = ByteBuffer.wrap(mScratch).order(ByteOrder.LITTLE_ENDIAN);
    private final byte[] mReadName = new byte[MAX_READ_NAME_LENGTH];
    private final long mUnmappedSearchStart;

    BamRecordReader(File bamFile, ValidationStringency validationStringency)
    {
        mSamReader = SamReaderFactory.makeDefault().validationStringency(validationStringency).open(bamFile);
        mBgzfReader = new BgzfReader(bamFile);
        mHeader = mSamReader.getFileHeader();
        mIndex = mSamReader.indexing().getIndex();
        mValidationStringency = validationStringency;
        long startOfLastLinearBin = mIndex.getStartOfLastLinearBin();
        if(startOfLastLinearBin != -1)
        {
            mUnmappedSearchStart = startOfLastLinearBin;
        }
        else
        {
            seekFirstRecord();
            mUnmappedSearchStart = mBgzfReader.virtualOffset();
        }
    }

    // Passes the records which start in the intervals to the action, stopping after the last interval. Other records in the
    // intervals' index chunks are skipped without decoding, which avoids htsjdk's overlap filter and its slow cigar decode.
    void readIntervals(List<QueryInterval> intervals, Consumer<SAMRecord> action)
    {
        BAMFileSpan span = BAMFileReader.getFileSpan(intervals.toArray(QueryInterval[]::new), mIndex);
        long[] chunks = span != null ? span.toCoordinateArray() : null;
        if(chunks == null)
        {
            return;
        }

        QueryInterval lastInterval = intervals.get(intervals.size() - 1);
        long recordNumber = 0;
        for(int i = 0; i < chunks.length; i += 2)
        {
            mBgzfReader.seek(chunks[i]);
            while(mBgzfReader.virtualOffset() < chunks[i + 1])
            {
                int recordSize = readRecordPrefix();
                ++recordNumber;
                int referenceIndex = mScratchView.getInt(4);
                int start = mScratchView.getInt(8) + 1;
                if(isAfter(referenceIndex, start, lastInterval))
                {
                    return;
                }
                else if(isStartInIntervals(referenceIndex, start, intervals))
                {
                    SAMRecord record = readRecordRest(recordSize);
                    validate(record, recordNumber);
                    action.accept(record);
                }
                else
                {
                    mBgzfReader.skipFully(recordSize - FIXED_FIELDS_SIZE);
                }
            }
        }
    }

    // Passes the unplaced unmapped records between two split points to the action. A null split point means the start or
    // end of the unmapped records. Fails unless reading lands exactly on the end split point, which proves the next task's
    // start is a real record start.
    void readUnmapped(@Nullable Long splitStartFileOffset, @Nullable Long splitEndFileOffset, Consumer<SAMRecord> action)
    {
        OptionalLong startVirtualOffset = splitStartFileOffset != null
                ? findRecordStart(splitStartFileOffset)
                : OptionalLong.of(unmappedSearchStart());
        OptionalLong endVirtualOffset = splitEndFileOffset != null ? findRecordStart(splitEndFileOffset) : OptionalLong.empty();
        if(startVirtualOffset.isEmpty())
        {
            return;
        }

        mBgzfReader.seek(startVirtualOffset.getAsLong());
        long recordNumber = 0;
        boolean isInUnmapped = false;
        while(endVirtualOffset.isPresent() ? mBgzfReader.virtualOffset() < endVirtualOffset.getAsLong() : mBgzfReader.hasMoreData())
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
                throw new IllegalStateException(PLACED_AFTER_UNMAPPED_ERROR);
            }
        }

        if(endVirtualOffset.isPresent())
        {
            checkSplitEnd(endVirtualOffset.getAsLong(), isInUnmapped);
        }
    }

    // The virtual offset where reading the unplaced unmapped records starts. Starts at the last linear index bin, so few
    // mapped records are read first.
    long unmappedSearchStart()
    {
        return mUnmappedSearchStart;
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
    private static boolean isAfter(int referenceIndex, int start, QueryInterval interval)
    {
        if(referenceIndex == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX || referenceIndex > interval.referenceIndex)
        {
            return true;
        }
        else
        {
            return referenceIndex == interval.referenceIndex && interval.end > 0 && start > interval.end;
        }
    }

    // Finds the first record start in the first BGZF block at or after the file offset, scanning later blocks if that block
    // has none. Tasks on both sides of a split find the same record start.
    private OptionalLong findRecordStart(long fileOffset)
    {
        OptionalLong blockAddress = mBgzfReader.findBlock(fileOffset);
        if(blockAddress.isEmpty())
        {
            return OptionalLong.empty();
        }

        long candidate = blockAddress.getAsLong() << 16;
        while(true)
        {
            mBgzfReader.seek(candidate);
            if(!mBgzfReader.hasMoreData())
            {
                return OptionalLong.empty();
            }
            else if(isRecordStart())
            {
                return OptionalLong.of(candidate);
            }
            else
            {
                mBgzfReader.seek(candidate);
                mBgzfReader.skipFully(1);
                candidate = mBgzfReader.virtualOffset();
            }
        }
    }

    // Checks if the next records parse as valid BAM records, as the TARS shard splitter does.
    private boolean isRecordStart()
    {
        for(int i = 0; i < VALIDATED_RECORD_COUNT; ++i)
        {
            if(!mBgzfReader.hasMoreData())
            {
                return i > 0;
            }
            else if(!skipValidRecord())
            {
                return false;
            }
        }
        return true;
    }

    // Skips one record if its fixed fields and read name are valid. Never reads past the end of the file.
    private boolean skipValidRecord()
    {
        if(mBgzfReader.read(mScratch, RECORD_PREFIX_SIZE) < RECORD_PREFIX_SIZE)
        {
            return false;
        }

        ByteBuffer prefix = mScratchView;
        int recordSize = prefix.getInt(0);
        int referenceIndex = prefix.getInt(4);
        int readNameLength = Byte.toUnsignedInt(prefix.get(12));
        int cigarOperatorCount = Short.toUnsignedInt(prefix.getShort(16));
        int flags = Short.toUnsignedInt(prefix.getShort(18));
        int readLength = prefix.getInt(20);
        long minRecordSize = FIXED_FIELDS_SIZE + readNameLength + 4L * cigarOperatorCount + (readLength + 1L) / 2 + readLength;
        boolean hasValidFields = isValidPosition(referenceIndex, prefix.getInt(8))
                && isValidPosition(prefix.getInt(24), prefix.getInt(28))
                && (referenceIndex != SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX || (flags & SAMFlag.READ_UNMAPPED.intValue()) != 0)
                && flags <= MAX_FLAGS
                && readNameLength >= 2
                && readLength >= 0
                && recordSize >= minRecordSize;
        if(!hasValidFields || mBgzfReader.read(mReadName, readNameLength) < readNameLength || mReadName[readNameLength - 1] != 0)
        {
            return false;
        }
        for(int i = 0; i < readNameLength - 1; ++i)
        {
            if(mReadName[i] < '!' || mReadName[i] > '~' || mReadName[i] == '@')
            {
                return false;
            }
        }

        long remainingSize = recordSize - FIXED_FIELDS_SIZE - readNameLength;
        return mBgzfReader.skip(remainingSize) == remainingSize;
    }

    private boolean isValidPosition(int referenceIndex, int position)
    {
        if(referenceIndex == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX)
        {
            return position == -1;
        }
        return referenceIndex >= 0 && referenceIndex < mHeader.getSequenceDictionary().size()
                && position >= 0 && position < mHeader.getSequence(referenceIndex).getSequenceLength();
    }

    private void checkSplitEnd(long endVirtualOffset, boolean isInUnmapped)
    {
        if(mBgzfReader.virtualOffset() != endVirtualOffset)
        {
            throw new IllegalStateException(format("BAM split point at virtual offset %d is not a record start", endVirtualOffset));
        }
        else if(isInUnmapped && readNextReferenceIndex() != SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX)
        {
            throw new IllegalStateException(PLACED_AFTER_UNMAPPED_ERROR);
        }
    }

    private int readNextReferenceIndex()
    {
        mBgzfReader.readFully(mScratch, 2 * Integer.BYTES);
        return mScratchView.getInt(Integer.BYTES);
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
        mBgzfReader.readFully(mScratch, Integer.BYTES);
        return mScratchView.getInt(0);
    }

    private SAMRecord readRecord()
    {
        return readRecordRest(readRecordPrefix());
    }

    private int readRecordPrefix()
    {
        mBgzfReader.readFully(mScratch, RECORD_PREFIX_SIZE);
        int recordSize = mScratchView.getInt(0);
        if(recordSize < FIXED_FIELDS_SIZE)
        {
            throw new SAMFormatException("Invalid record length: " + recordSize);
        }
        return recordSize;
    }

    private SAMRecord readRecordRest(int recordSize)
    {
        ByteBuffer prefix = mScratchView;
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
