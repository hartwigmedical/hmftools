package com.hartwig.hmftools.common.bam.reader;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertThrows;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HexFormat;
import java.util.List;
import java.util.Random;

import org.junit.Test;

import htsjdk.samtools.cram.structure.CompressorCache;
import htsjdk.samtools.cram.structure.block.BlockCompressionMethod;

public class Rans4x8DecoderTest
{
    private static final int[] ORDERS = { 0, 1 };

    @Test
    public void testDecode()
    {
        List<byte[]> inputs = new ArrayList<>();
        // Sizes around the 4 interleaved lanes and their remainders.
        for(int size = 0; size <= 9; ++size)
        {
            inputs.add(Arrays.copyOf("ACGTTGCAN".getBytes(), size));
        }
        inputs.add(repeated((byte) 'A', 1000));
        inputs.add(allSymbols());
        inputs.add(baseQualLike(new Random(1), 100_000));

        Rans4x8Decoder decoder = new Rans4x8Decoder();
        for(int order : ORDERS)
        {
            for(byte[] input : inputs)
            {
                assertArrayEquals(input, decoder.decode(compress(input, order)));
            }
        }
    }

    @Test
    public void testDecodeRandom()
    {
        // Random sizes and symbol distributions, from a single symbol to all 256.
        Random random = new Random(2);
        Rans4x8Decoder decoder = new Rans4x8Decoder();
        for(int i = 0; i < 500; ++i)
        {
            int size = random.nextInt(i % 10 == 0 ? 50_000 : 2_000);
            int symbolCount = 1 + random.nextInt(256);
            double skew = random.nextDouble() * 3;
            byte[] input = new byte[size];
            for(int j = 0; j < size; ++j)
            {
                input[j] = (byte) (int) (symbolCount * Math.pow(random.nextDouble(), 1 + skew));
            }
            for(int order : ORDERS)
            {
                assertArrayEquals(input, decoder.decode(compress(input, order)));
            }
        }
    }

    @Test
    public void testDecodeOrder1ZeroFreq()
    {
        // Order 1 stores a frequency of 4096 as 0. Contexts 0 and A each always give A, and the states never change.
        byte[] stateBytes = { 0, 0, (byte) 0x80, 0 };
        byte[] compressed = concat(
                new byte[] { 1, 25, 0, 0, 0, 8, 0, 0, 0 },
                new byte[] { 0, 'A', 0, 0, 'A', 'A', 0, 0, 0 },
                stateBytes, stateBytes, stateBytes, stateBytes);

        byte[] expected = "AAAAAAAA".getBytes();
        assertArrayEquals(expected, new CompressorCache().getCompressorForMethod(BlockCompressionMethod.RANS, 1).uncompress(compressed));
        assertArrayEquals(expected, new Rans4x8Decoder().decode(compressed));
    }

    @Test
    public void testDecodeHtscodecs()
    {
        // Base qual blocks of fake reads, from CRAM 3.0 files written by samtools 1.25, whose rANS encoder is htscodecs, not htsjdk.
        // They decode to 263 and 871 bytes, so each leaves 3 bytes after the lanes' equal shares.
        byte[] order0 = HexFormat.of().parseHex(
                "00460000000701000002809b0a8156168329258ae5009940000c30ff090f088e181486a0e30844f50479c81332743a51"
                        + "553c5443cc5db17b1c1262607fb3dae4ef8bbe825bfe480e00921e0ce44608");
        byte[] order1 = HexFormat.of().parseHex(
                "019f00000067030000000287ff1688000002028de30a80871680fb25809a000a0280cd0a8e6616662566001602809c0a"
                        + "80ad168dc42580f200250280850a80b2168137258d9100000080870e821ed10e8eadd200b8922975ec75ed5c7370f83c"
                        + "9ff1efa4ecbc9547a4481540e3bdd953064d6859b4ae093ee0376e81d5f472028f6a2ce1d39ecfccadc12be5eeb2060b"
                        + "05d2c01ea900349a2b9d2e4a140f2c2a7c77e38c399d3128");

        Rans4x8Decoder decoder = new Rans4x8Decoder();
        for(byte[] compressed : List.of(order0, order1))
        {
            byte[] htsjdkDecoded =
                    new CompressorCache().getCompressorForMethod(BlockCompressionMethod.RANS, compressed[0]).uncompress(compressed);
            assertArrayEquals(htsjdkDecoded, decoder.decode(compressed));
        }
    }

    @Test
    public void testDecodeInvalid()
    {
        Rans4x8Decoder decoder = new Rans4x8Decoder();
        for(int order : ORDERS)
        {
            byte[] input = baseQualLike(new Random(3), 2000);
            byte[] compressed = compress(input, order);

            byte[] unknownOrder = compressed.clone();
            unknownOrder[0] = 2;
            assertThrows(IllegalArgumentException.class, () -> decoder.decode(unknownOrder));

            byte[] wrongCompressedSize = Arrays.copyOf(compressed, compressed.length - 1);
            assertThrows(IllegalArgumentException.class, () -> decoder.decode(wrongCompressedSize));

            byte[] truncated = withCompressedSize(Arrays.copyOf(compressed, compressed.length - 1));
            assertThrows(IllegalArgumentException.class, () -> decoder.decode(truncated));

            byte[] trailingByte = withCompressedSize(Arrays.copyOf(compressed, compressed.length + 1));
            assertThrows(IllegalArgumentException.class, () -> decoder.decode(trailingByte));

            // A corrupt byte in the encoded data leaves the decoder in an invalid state.
            byte[] corruptData = compressed.clone();
            corruptData[compressed.length / 2] ^= 1;
            assertThrows(IllegalArgumentException.class, () -> decoder.decode(corruptData));

            // The decoder recovers after invalid input.
            assertArrayEquals(input, decoder.decode(compressed));
        }

        // The order 0 frequency table lists B (slots 0-2047) before A (slots 2048-4094), but symbols must ascend.
        // The first state is slot 2050 of A, which decodes to A and ends in the final state, so htsjdk accepts the stream.
        byte[] stateBytes = { 0, 0, (byte) 0x80, 0 };
        byte[] descendingSymbols = concat(
                new byte[] { 0, 23, 0, 0, 0, 1, 0, 0, 0 },
                new byte[] { 'B', (byte) 0x88, 0, 'A', (byte) 0x87, (byte) 0xFF, 0 },
                new byte[] { 2, 0x28, 0, 1 }, stateBytes, stateBytes, stateBytes);
        byte[] htsjdkDecoded = new CompressorCache().getCompressorForMethod(BlockCompressionMethod.RANS, 0).uncompress(descendingSymbols);
        assertArrayEquals("A".getBytes(), htsjdkDecoded);
        assertThrows(IllegalArgumentException.class, () -> decoder.decode(descendingSymbols));

        // A has slots 0-2047, and the first state is in unassigned slot 3000.
        byte[] unassignedSlot = concat(
                new byte[] { 0, 21, 0, 0, 0, 1, 0, 0, 0 },
                new byte[] { 'A', (byte) 0x88, 0, 0 },
                new byte[] { (byte) 0xB8, 0x0B, 0, 8 }, stateBytes, stateBytes, stateBytes,
                new byte[] { 0 });
        assertThrows(IllegalArgumentException.class, () -> new Rans4x8Decoder().decode(unassignedSlot));

        // There is nothing to decode, but the first state is not the final state.
        byte[] wrongFinalState = concat(
                new byte[] { 0, 20, 0, 0, 0, 0, 0, 0, 0 },
                new byte[] { 'A', (byte) 0x88, 0, 0 },
                new byte[] { 1, 0, (byte) 0x80, 0 }, stateBytes, stateBytes, stateBytes);
        assertThrows(IllegalArgumentException.class, () -> decoder.decode(wrongFinalState));
    }

    private static byte[] compress(byte[] input, int order)
    {
        return new CompressorCache().getCompressorForMethod(BlockCompressionMethod.RANS, order).compress(input);
    }

    private static byte[] withCompressedSize(byte[] compressed)
    {
        int compressedSize = compressed.length - 9;
        for(int i = 0; i < 4; ++i)
        {
            compressed[1 + i] = (byte) (compressedSize >>> (8 * i));
        }
        return compressed;
    }

    private static byte[] concat(byte[]... parts)
    {
        byte[] joined = new byte[Arrays.stream(parts).mapToInt(part -> part.length).sum()];
        int offset = 0;
        for(byte[] part : parts)
        {
            System.arraycopy(part, 0, joined, offset, part.length);
            offset += part.length;
        }
        return joined;
    }

    private static byte[] repeated(byte symbol, int size)
    {
        byte[] input = new byte[size];
        Arrays.fill(input, symbol);
        return input;
    }

    private static byte[] allSymbols()
    {
        byte[] input = new byte[256 * 20];
        for(int i = 0; i < input.length; ++i)
        {
            input[i] = (byte) (i * 7);
        }
        return input;
    }

    private static byte[] baseQualLike(Random random, int size)
    {
        byte[] input = new byte[size];
        for(int i = 0; i < size; ++i)
        {
            input[i] = (byte) (2 + Math.min(39, (int) Math.abs(random.nextGaussian() * 8 + 30)));
        }
        return input;
    }
}
