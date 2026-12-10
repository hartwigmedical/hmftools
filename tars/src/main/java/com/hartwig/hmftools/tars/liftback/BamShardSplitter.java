package com.hartwig.hmftools.tars.liftback;

import static java.lang.String.format;

import static htsjdk.samtools.util.BlockCompressedFilePointerUtil.getBlockAddress;
import static htsjdk.samtools.util.BlockCompressedFilePointerUtil.makeFilePointer;
import static htsjdk.samtools.util.BlockCompressedStreamConstants.BGZF_ID1;
import static htsjdk.samtools.util.BlockCompressedStreamConstants.BGZF_ID2;
import static htsjdk.samtools.util.BlockCompressedStreamConstants.BGZF_LEN;
import static htsjdk.samtools.util.BlockCompressedStreamConstants.BLOCK_HEADER_LENGTH;
import static htsjdk.samtools.util.BlockCompressedStreamConstants.GZIP_CM_DEFLATE;
import static htsjdk.samtools.util.BlockCompressedStreamConstants.GZIP_FLG;
import static htsjdk.samtools.util.BlockCompressedStreamConstants.GZIP_ID1;
import static htsjdk.samtools.util.BlockCompressedStreamConstants.GZIP_ID2;
import static htsjdk.samtools.util.BlockCompressedStreamConstants.GZIP_XLEN;

import java.io.Closeable;
import java.io.File;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.util.ArrayList;
import java.util.Iterator;
import java.util.List;
import java.util.NoSuchElementException;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.BAMRecordCodec;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.util.BinaryCodec;
import htsjdk.samtools.util.BlockCompressedInputStream;

// Splits a name-grouped BAM into shards that each start on a new read name, so the shards can be read in parallel. The BAM
// has no index, so a split point is found from the bytes, the same way Hadoop-BAM's split guesser finds one:
//   - from a target offset in the file, find the next BGZF block header
//   - in that block's data, find the first offset where 4 consecutive records parse as BAM records
//   - decode records from there until the read name changes; that record starts the next shard
// A shard ends where the next one starts, and reading a shard past that point fails.
public final class BamShardSplitter
{
    private static final int BLOCK_SCAN_LENGTH = 64 * 1024;
    private static final int RECORD_SCAN_LENGTH = 4 * 64 * 1024;
    private static final int VALIDATED_RECORD_COUNT = 4;

    // BAM record fields as offsets from the start of a record, see the SAM specification section 4.2
    private static final int BLOCK_SIZE_LENGTH = 4;
    private static final int REFERENCE_INDEX_OFFSET = 4;
    private static final int READ_NAME_LENGTH_OFFSET = 12;
    private static final int MATE_REFERENCE_INDEX_OFFSET = 24;
    private static final int READ_NAME_OFFSET = 36;

    public static List<ShardRange> computeSplits(final File bam, final SAMFileHeader header, final int shardCount)
            throws IOException
    {
        long firstRecordVptr = headerEndVptr(bam);
        List<GroupBoundary> boundaries = new ArrayList<>();
        long lastBlockAddress = getBlockAddress(firstRecordVptr);
        for(int k = 1; k < shardCount; ++k)
        {
            long targetOffset = bam.length() * k / shardCount;
            if(targetOffset > lastBlockAddress)
            {
                Long blockStart = findBlockStart(bam, targetOffset);
                GroupBoundary boundary = blockStart != null ? firstGroupBoundary(bam, header, blockStart) : null;
                if(boundary == null)
                {
                    // no record or read-name change after this offset, so the rest of the file stays in the last shard
                    break;
                }

                boundaries.add(boundary);
                lastBlockAddress = getBlockAddress(boundary.vptr());
            }
        }

        List<ShardRange> ranges = new ArrayList<>();
        long startVptr = firstRecordVptr;
        for(GroupBoundary boundary : boundaries)
        {
            ranges.add(new ShardRange(startVptr, boundary));
            startVptr = boundary.vptr();
        }
        ranges.add(new ShardRange(startVptr, null));
        return ranges;
    }

    private static long headerEndVptr(final File bam) throws IOException
    {
        try(BlockCompressedInputStream stream = new BlockCompressedInputStream(bam))
        {
            BinaryCodec codec = new BinaryCodec(stream);
            codec.readBytes(new byte[4]);             // "BAM\1"
            int textLength = codec.readInt();
            codec.readBytes(new byte[textLength]);    // header text
            int refCount = codec.readInt();
            for(int i = 0; i < refCount; ++i)
            {
                int nameLength = codec.readInt();
                codec.readBytes(new byte[nameLength]); // reference name
                codec.readInt();                      // reference length
            }
            return stream.getFilePointer();
        }
    }

    @Nullable
    private static Long findBlockStart(final File bam, final long targetOffset) throws IOException
    {
        try(RandomAccessFile file = new RandomAccessFile(bam, "r"))
        {
            byte[] buffer = new byte[BLOCK_SCAN_LENGTH];
            long offset = targetOffset;
            while(offset <= file.length() - BLOCK_HEADER_LENGTH)
            {
                file.seek(offset);
                int read = file.read(buffer);
                for(int i = 0; i + BLOCK_HEADER_LENGTH <= read; ++i)
                {
                    if(isBlockHeader(buffer, i))
                    {
                        return offset + i;
                    }
                }

                offset += read - BLOCK_HEADER_LENGTH + 1;
            }
        }
        return null;
    }

    private static boolean isBlockHeader(final byte[] buffer, final int offset)
    {
        return buffer[offset] == GZIP_ID1 && (buffer[offset + 1] & 0xFF) == GZIP_ID2
                && buffer[offset + 2] == GZIP_CM_DEFLATE && buffer[offset + 3] == GZIP_FLG
                && buffer[offset + 10] == GZIP_XLEN && buffer[offset + 11] == 0
                && buffer[offset + 12] == BGZF_ID1 && buffer[offset + 13] == BGZF_ID2
                && buffer[offset + 14] == BGZF_LEN && buffer[offset + 15] == 0;
    }

    @Nullable
    private static GroupBoundary firstGroupBoundary(final File bam, final SAMFileHeader header, final long blockStart)
            throws IOException
    {
        try(BlockCompressedInputStream stream = new BlockCompressedInputStream(bam))
        {
            stream.seek(makeFilePointer(blockStart));
            byte[] window = stream.readNBytes(RECORD_SCAN_LENGTH);
            Integer recordOffset = firstRecordOffset(
                    window, window.length < RECORD_SCAN_LENGTH, header.getSequenceDictionary().size());
            if(recordOffset == null)
            {
                return null;
            }

            stream.seek(makeFilePointer(blockStart));
            stream.skipNBytes(recordOffset);
            BAMRecordCodec codec = new BAMRecordCodec(header);
            codec.setInputStream(stream);

            String firstName = null;
            long recordVptr = stream.getFilePointer();
            SAMRecord record;
            while((record = codec.decode()) != null)
            {
                if(firstName == null)
                {
                    firstName = record.getReadName();
                }
                else if(!record.getReadName().equals(firstName))
                {
                    return new GroupBoundary(recordVptr, record.getReadName());
                }

                recordVptr = stream.getFilePointer();
            }
            return null;
        }
    }

    @Nullable
    private static Integer firstRecordOffset(final byte[] window, final boolean endOfFile, final int referenceCount)
    {
        ByteBuffer buffer = ByteBuffer.wrap(window).order(ByteOrder.LITTLE_ENDIAN);
        for(int offset = 0; offset < window.length; ++offset)
        {
            if(isRecordStart(buffer, offset, endOfFile, referenceCount))
            {
                return offset;
            }
        }
        return null;
    }

    private static boolean isRecordStart(
            final ByteBuffer buffer, final int offset, final boolean endOfFile, final int referenceCount)
    {
        int recordStart = offset;
        for(int i = 0; i < VALIDATED_RECORD_COUNT; ++i)
        {
            if(recordStart == buffer.limit())
            {
                return endOfFile && i > 0;
            }

            if(!isRecord(buffer, recordStart, referenceCount))
            {
                return false;
            }

            recordStart += BLOCK_SIZE_LENGTH + buffer.getInt(recordStart);
        }
        return true;
    }

    private static boolean isRecord(final ByteBuffer buffer, final int offset, final int referenceCount)
    {
        int readNameStart = offset + READ_NAME_OFFSET;
        if(readNameStart > buffer.limit())
        {
            return false;
        }

        int blockSize = buffer.getInt(offset);
        int referenceIndex = buffer.getInt(offset + REFERENCE_INDEX_OFFSET);
        int mateReferenceIndex = buffer.getInt(offset + MATE_REFERENCE_INDEX_OFFSET);
        int readNameLength = buffer.get(offset + READ_NAME_LENGTH_OFFSET) & 0xFF;
        long recordEnd = offset + (long) BLOCK_SIZE_LENGTH + blockSize;
        if(referenceIndex < -1 || referenceIndex >= referenceCount || mateReferenceIndex < -1 || mateReferenceIndex >= referenceCount
                || readNameLength < 2 || blockSize < READ_NAME_OFFSET - BLOCK_SIZE_LENGTH + readNameLength
                || recordEnd > buffer.limit())
        {
            return false;
        }

        int readNameEnd = readNameStart + readNameLength - 1;
        for(int i = readNameStart; i < readNameEnd; ++i)
        {
            if(buffer.get(i) < '!' || buffer.get(i) > '~')
            {
                return false;
            }
        }
        return buffer.get(readNameEnd) == 0;
    }

    // a shard runs from its start to the next shard's first record, or to the end of the file when end is null
    public record ShardRange(long startVptr, @Nullable GroupBoundary end)
    {
    }

    // the first record of a read-name group: where it starts in the file and its read name
    public record GroupBoundary(long vptr, String readName)
    {
    }

    public static final class ShardRecordIterator implements Iterator<SAMRecord>, Closeable
    {
        private final BlockCompressedInputStream mStream;
        private final BAMRecordCodec mCodec;
        @Nullable
        private final GroupBoundary mEnd;
        private final long mStartBlockAddress;
        private volatile long mConsumedBytes;
        @Nullable
        private String mLastReadName;
        @Nullable
        private SAMRecord mNext;

        public ShardRecordIterator(final File bam, final SAMFileHeader header, final ShardRange range) throws IOException
        {
            mStream = new BlockCompressedInputStream(bam);
            mStream.seek(range.startVptr());
            mCodec = new BAMRecordCodec(header);
            mCodec.setInputStream(mStream);
            mEnd = range.end();
            mStartBlockAddress = getBlockAddress(range.startVptr());
            mNext = readNext();
        }

        public long consumedBytes() { return mConsumedBytes; }

        @Nullable
        private SAMRecord readNext()
        {
            long filePointer = mStream.getFilePointer();
            mConsumedBytes = getBlockAddress(filePointer) - mStartBlockAddress;
            if(mEnd != null && filePointer >= mEnd.vptr())
            {
                if(filePointer != mEnd.vptr() || mEnd.readName().equals(mLastReadName))
                {
                    throw new IllegalStateException(format(
                            "shard end(%d) is not a read-name boundary: reached(%d) lastRead(%s) nextRead(%s)",
                            mEnd.vptr(), filePointer, mLastReadName, mEnd.readName()));
                }
                return null;
            }

            SAMRecord record = mCodec.decode();
            if(record != null)
            {
                mLastReadName = record.getReadName();
            }
            return record;
        }

        @Override
        public boolean hasNext()
        {
            return mNext != null;
        }

        @Override
        public SAMRecord next()
        {
            if(mNext == null)
            {
                throw new NoSuchElementException();
            }

            SAMRecord record = mNext;
            mNext = readNext();
            return record;
        }

        @Override
        public void close() throws IOException
        {
            mStream.close();
        }
    }
}
