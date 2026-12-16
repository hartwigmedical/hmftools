package com.hartwig.hmftools.common.bam.reader;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;

import java.io.File;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import htsjdk.samtools.util.BlockCompressedOutputStream;

public class BgzfReaderTest
{
    @Rule
    public TemporaryFolder mTempFolder = new TemporaryFolder();

    // One BGZF block each, followed by the empty end-of-file block.
    private final List<byte[]> mBlocks = List.of(randomBytes(10, 1), randomBytes(5000, 2), randomBytes(3, 3));

    @Test
    public void testReadFully()
    {
        BgzfFile bgzfFile = writeBgzf(mBlocks);
        try(BgzfReader reader = new BgzfReader(bgzfFile.file()))
        {
            reader.seek(bgzfFile.blockStarts().get(0));
            byte[] firstAndPartOfSecond = new byte[20];
            reader.readFully(firstAndPartOfSecond, 20);
            assertArrayEquals(concat(mBlocks.get(0), Arrays.copyOf(mBlocks.get(1), 10)), firstAndPartOfSecond);

            byte[] restOfSecond = new byte[mBlocks.get(1).length - 10];
            reader.readFully(restOfSecond, restOfSecond.length);
            assertArrayEquals(Arrays.copyOfRange(mBlocks.get(1), 10, mBlocks.get(1).length), restOfSecond);

            // At the end of a block, the virtual offset points to the start of the next block, as in htsjdk.
            assertEquals((long) bgzfFile.blockStarts().get(2), reader.virtualOffset());
        }
    }

    @Test
    public void testSeek()
    {
        BgzfFile bgzfFile = writeBgzf(mBlocks);
        try(BgzfReader reader = new BgzfReader(bgzfFile.file()))
        {
            long secondBlockOffset7 = bgzfFile.blockStarts().get(1) + 7;
            reader.seek(secondBlockOffset7);
            assertEquals(secondBlockOffset7, reader.virtualOffset());
            byte[] bytes = new byte[5];
            reader.readFully(bytes, 5);
            assertArrayEquals(Arrays.copyOfRange(mBlocks.get(1), 7, 12), bytes);

            reader.seek(bgzfFile.blockStarts().get(0));
            reader.readFully(bytes, 5);
            assertArrayEquals(Arrays.copyOf(mBlocks.get(0), 5), bytes);

            assertThrows(IllegalArgumentException.class, () -> reader.seek(bgzfFile.blockStarts().get(0) + 11));
        }
    }

    @Test
    public void testReadFullyInvalid()
    {
        BgzfFile bgzfFile = writeBgzf(mBlocks);
        long secondBlockAddress = bgzfFile.blockStarts().get(1) >>> 16;
        long thirdBlockAddress = bgzfFile.blockStarts().get(2) >>> 16;
        int totalSize = mBlocks.stream().mapToInt(block -> block.length).sum();

        // Reading past the last block.
        assertThrows(IllegalStateException.class, () -> readAll(bgzfFile, totalSize + 1));

        // Each corruption is in the second block, which reading all the bytes must reach.
        File badHeader = corruptCopy(bgzfFile.file(), secondBlockAddress, "bad_header.gz");
        assertThrows(IllegalStateException.class, () -> readAll(new BgzfFile(badHeader, bgzfFile.blockStarts()), totalSize));

        File badData = corruptCopy(bgzfFile.file(), (secondBlockAddress + thirdBlockAddress) / 2, "bad_data.gz");
        assertThrows(IllegalStateException.class, () -> readAll(new BgzfFile(badData, bgzfFile.blockStarts()), totalSize));

        File badCrc = corruptCopy(bgzfFile.file(), thirdBlockAddress - 8, "bad_crc.gz");
        assertThrows(IllegalStateException.class, () -> readAll(new BgzfFile(badCrc, bgzfFile.blockStarts()), totalSize));

        File truncated = truncatedCopy(bgzfFile.file(), secondBlockAddress + 30);
        assertThrows(IllegalStateException.class, () -> readAll(new BgzfFile(truncated, bgzfFile.blockStarts()), totalSize));
    }

    private record BgzfFile(
            File file,
            List<Long> blockStarts
    )
    {
    }

    private BgzfFile writeBgzf(List<byte[]> blocks)
    {
        File file = new File(mTempFolder.getRoot(), "test.gz");
        List<Long> blockStarts = new ArrayList<>();
        try(BlockCompressedOutputStream stream = new BlockCompressedOutputStream(file))
        {
            for(byte[] block : blocks)
            {
                blockStarts.add(stream.getFilePointer());
                stream.write(block);
                // Ends the block.
                stream.flush();
            }
        }
        catch(IOException e)
        {
            throw new UncheckedIOException(e);
        }
        return new BgzfFile(file, blockStarts);
    }

    private static void readAll(BgzfFile bgzfFile, int size)
    {
        try(BgzfReader reader = new BgzfReader(bgzfFile.file()))
        {
            reader.seek(bgzfFile.blockStarts().get(0));
            reader.readFully(new byte[size], size);
        }
    }

    private File corruptCopy(File file, long position, String name)
    {
        File copy = copy(file, name);
        try(RandomAccessFile randomAccessFile = new RandomAccessFile(copy, "rw"))
        {
            randomAccessFile.seek(position);
            int value = randomAccessFile.read();
            randomAccessFile.seek(position);
            randomAccessFile.write(value ^ 0xFF);
        }
        catch(IOException e)
        {
            throw new UncheckedIOException(e);
        }
        return copy;
    }

    private File truncatedCopy(File file, long size)
    {
        File copy = copy(file, "truncated.gz");
        try(RandomAccessFile randomAccessFile = new RandomAccessFile(copy, "rw"))
        {
            randomAccessFile.setLength(size);
        }
        catch(IOException e)
        {
            throw new UncheckedIOException(e);
        }
        return copy;
    }

    private File copy(File file, String name)
    {
        File copy = new File(mTempFolder.getRoot(), name);
        try
        {
            Files.copy(file.toPath(), copy.toPath());
        }
        catch(IOException e)
        {
            throw new UncheckedIOException(e);
        }
        return copy;
    }

    private static byte[] randomBytes(int size, long seed)
    {
        byte[] bytes = new byte[size];
        new Random(seed).nextBytes(bytes);
        return bytes;
    }

    private static byte[] concat(byte[] first, byte[] second)
    {
        byte[] joined = Arrays.copyOf(first, first.length + second.length);
        System.arraycopy(second, 0, joined, first.length, second.length);
        return joined;
    }
}
