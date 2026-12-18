package com.hartwig.hmftools.common.bam.reader;

import static java.lang.String.format;

import java.io.File;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.io.UncheckedIOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.util.OptionalLong;
import java.util.zip.CRC32;
import java.util.zip.DataFormatException;
import java.util.zip.Inflater;

// Reads a BGZF file, the compressed format of BAM files, at virtual offsets. It is faster than htsjdk's reader, which
// reads each small field through several layers of streams. Also checks each block's CRC, which htsjdk skips by default.
final class BgzfReader implements AutoCloseable
{
    private static final int HEADER_SIZE = 18;
    private static final int FOOTER_SIZE = 8;
    private static final int MAX_BLOCK_SIZE = 1 << 16;
    private static final int FILE_BUFFER_SIZE = 4 * MAX_BLOCK_SIZE;

    private final File mFile;
    private final RandomAccessFile mRandomAccessFile;
    private final long mFileSize;
    private final Inflater mInflater = new Inflater(true);
    private final CRC32 mCrc = new CRC32();

    private final byte[] mFileBuffer = new byte[FILE_BUFFER_SIZE];
    private final ByteBuffer mFileBufferView = ByteBuffer.wrap(mFileBuffer).order(ByteOrder.LITTLE_ENDIAN);
    private long mFileBufferStart;
    private int mFileBufferSize;

    private final byte[] mBlock = new byte[MAX_BLOCK_SIZE];
    private long mBlockAddress = -1;
    private int mBlockCompressedSize;
    private int mBlockSize;
    private int mBlockOffset;

    BgzfReader(File file)
    {
        mFile = file;
        try
        {
            mRandomAccessFile = new RandomAccessFile(file, "r");
            mFileSize = mRandomAccessFile.length();
        }
        catch(IOException e)
        {
            throw new UncheckedIOException("failed to open BGZF file: " + file, e);
        }
    }

    // Moves to a virtual offset. Its upper 48 bits are the block's file offset and its lower 16 the offset in the
    // inflated block.
    void seek(long virtualOffset)
    {
        long blockAddress = virtualOffset >>> 16;
        int blockOffset = (int) (virtualOffset & 0xFFFF);
        if(blockAddress != mBlockAddress)
        {
            loadBlock(blockAddress);
        }
        if(blockOffset > mBlockSize)
        {
            throw new IllegalArgumentException(format(
                    "%s: virtual offset %d points past the end of its %d byte block", mFile, virtualOffset, mBlockSize));
        }
        mBlockOffset = blockOffset;
    }

    // At the end of a block, gives the start of the next block, as htsjdk does, so index chunk ends compare the same way.
    long virtualOffset()
    {
        if(mBlockOffset == mBlockSize)
        {
            return (mBlockAddress + mBlockCompressedSize) << 16;
        }
        return (mBlockAddress << 16) | mBlockOffset;
    }

    void readFully(byte[] dest, int length)
    {
        int readSize = read(dest, length);
        if(readSize < length)
        {
            throw new IllegalStateException(format("%s: file ends with %d bytes still to read", mFile, length - readSize));
        }
    }

    int read(byte[] dest, int length)
    {
        int destOffset = 0;
        while(destOffset < length && hasMoreData())
        {
            int copySize = Math.min(length - destOffset, mBlockSize - mBlockOffset);
            System.arraycopy(mBlock, mBlockOffset, dest, destOffset, copySize);
            mBlockOffset += copySize;
            destOffset += copySize;
        }
        return destOffset;
    }

    void skipFully(long length)
    {
        long skippedSize = skip(length);
        if(skippedSize < length)
        {
            throw new IllegalStateException(format("%s: file ends with %d bytes still to skip", mFile, length - skippedSize));
        }
    }

    long skip(long length)
    {
        long skippedSize = 0;
        while(skippedSize < length && hasMoreData())
        {
            int skipSize = (int) Math.min(length - skippedSize, mBlockSize - mBlockOffset);
            mBlockOffset += skipSize;
            skippedSize += skipSize;
        }
        return skippedSize;
    }

    // Finds the first BGZF block header at or after the file offset, by its magic bytes.
    OptionalLong findBlock(long fileOffset)
    {
        for(long offset = fileOffset; offset + HEADER_SIZE <= mFileSize; ++offset)
        {
            if(isBgzfHeader(bufferFileBytes(offset, HEADER_SIZE)))
            {
                return OptionalLong.of(offset);
            }
        }
        return OptionalLong.empty();
    }

    // Loads the next block when the current one is used up. Returns false only at the end of the file.
    boolean hasMoreData()
    {
        while(mBlockOffset == mBlockSize)
        {
            long nextBlockAddress = mBlockAddress + mBlockCompressedSize;
            if(nextBlockAddress >= mFileSize)
            {
                return false;
            }
            loadBlock(nextBlockAddress);
        }
        return true;
    }

    @Override
    public void close()
    {
        mInflater.end();
        try
        {
            mRandomAccessFile.close();
        }
        catch(IOException e)
        {
            throw new UncheckedIOException(e);
        }
    }

    // Inflates the block at the file offset and checks its CRC.
    private void loadBlock(long blockAddress)
    {
        int compressedSize = readCompressedSize(blockAddress);
        int blockStart = bufferFileBytes(blockAddress, compressedSize);
        int footerStart = blockStart + compressedSize - FOOTER_SIZE;
        int expectedCrc = mFileBufferView.getInt(footerStart);
        int size = mFileBufferView.getInt(footerStart + 4);
        if(size < 0 || size > MAX_BLOCK_SIZE)
        {
            throw new IllegalStateException(format("%s: BGZF block at offset %d has invalid size %d", mFile, blockAddress, size));
        }

        inflate(blockAddress, blockStart + HEADER_SIZE, compressedSize - HEADER_SIZE - FOOTER_SIZE, size);
        mCrc.reset();
        mCrc.update(mBlock, 0, size);
        if((int) mCrc.getValue() != expectedCrc)
        {
            throw new IllegalStateException(format("%s: BGZF block at offset %d fails its CRC check", mFile, blockAddress));
        }

        mBlockAddress = blockAddress;
        mBlockCompressedSize = compressedSize;
        mBlockSize = size;
        mBlockOffset = 0;
    }

    private int readCompressedSize(long blockAddress)
    {
        int headerStart = bufferFileBytes(blockAddress, HEADER_SIZE);
        if(!isBgzfHeader(headerStart))
        {
            throw new IllegalStateException(format("%s: invalid BGZF block header at offset %d", mFile, blockAddress));
        }

        int compressedSize = Short.toUnsignedInt(mFileBufferView.getShort(headerStart + 16)) + 1;
        if(compressedSize < HEADER_SIZE + FOOTER_SIZE)
        {
            throw new IllegalStateException(
                    format("%s: BGZF block at offset %d has invalid compressed size %d", mFile, blockAddress, compressedSize));
        }
        return compressedSize;
    }

    private boolean isBgzfHeader(int headerStart)
    {
        ByteBuffer header = mFileBufferView;
        return Byte.toUnsignedInt(header.get(headerStart)) == 31
                && Byte.toUnsignedInt(header.get(headerStart + 1)) == 139
                && header.get(headerStart + 2) == 8
                && header.get(headerStart + 3) == 4
                && header.getShort(headerStart + 10) == 6
                && header.get(headerStart + 12) == 'B'
                && header.get(headerStart + 13) == 'C'
                && header.getShort(headerStart + 14) == 2;
    }

    private void inflate(long blockAddress, int dataStart, int dataSize, int size)
    {
        mInflater.reset();
        mInflater.setInput(mFileBuffer, dataStart, dataSize);
        try
        {
            int inflatedSize = mInflater.inflate(mBlock, 0, size);
            if(inflatedSize != size || !mInflater.finished() || mInflater.getRemaining() != 0)
            {
                throw new IllegalStateException(
                        format("%s: BGZF block at offset %d does not inflate to %d bytes", mFile, blockAddress, size));
            }
        }
        catch(DataFormatException e)
        {
            throw new IllegalStateException(format("%s: corrupt BGZF block at offset %d", mFile, blockAddress), e);
        }
    }

    // Makes sure the file bytes are in the file buffer and returns their offset in it. Reads several blocks at once to
    // save file reads.
    private int bufferFileBytes(long fileOffset, int size)
    {
        boolean isBuffered = fileOffset >= mFileBufferStart && fileOffset + size <= mFileBufferStart + mFileBufferSize;
        if(!isBuffered)
        {
            if(fileOffset + size > mFileSize)
            {
                throw new IllegalStateException(format("%s: file ends inside the BGZF block at offset %d", mFile, fileOffset));
            }
            try
            {
                int bufferSize = (int) Math.min(mFileBuffer.length, mFileSize - fileOffset);
                mRandomAccessFile.seek(fileOffset);
                mRandomAccessFile.readFully(mFileBuffer, 0, bufferSize);
                mFileBufferStart = fileOffset;
                mFileBufferSize = bufferSize;
            }
            catch(IOException e)
            {
                throw new UncheckedIOException("failed to read BGZF file: " + mFile, e);
            }
        }
        return (int) (fileOffset - mFileBufferStart);
    }
}
