package com.hartwig.hmftools.common.bam.reader;

import java.util.Arrays;

// Decodes CRAM blocks compressed with rANS 4x8. Replaces the htsjdk decoder, which is slow because it clears large tables
// for every block, and which can silently return wrong data for corrupt blocks.
final class Rans4x8Decoder
{
    private static final int SYMBOL_COUNT = 256;
    private static final int FREQ_BITS = 12;
    private static final int TOTAL_FREQ = 1 << FREQ_BITS;
    private static final int SLOT_MASK = TOTAL_FREQ - 1;
    private static final int STATE_LOWER_BOUND = 1 << 23;
    private static final int LANE_COUNT = 4;
    private static final int HEADER_SIZE = 9;

    // Per context, maps each frequency slot to its symbol, its offset in the symbol's range and the symbol's frequency,
    // packed in one int.
    private final int[] mSlotEntries = new int[SYMBOL_COUNT * TOTAL_FREQ];
    private final int[] mContextFreqTotals = new int[SYMBOL_COUNT];
    private final int[] mStates = new int[LANE_COUNT];

    private byte[] mIn;
    private int mInPos;

    // Decodes one rANS 4x8 block. Fails on any corrupt or inconsistent data.
    byte[] decode(byte[] compressed)
    {
        if(compressed.length == 0)
        {
            return new byte[0];
        }
        if(compressed.length < HEADER_SIZE)
        {
            throw new IllegalArgumentException("rANS stream of " + compressed.length + " bytes is shorter than its header");
        }

        mIn = compressed;
        mInPos = 0;
        int order = readByte();
        int compressedSize = readInt();
        if(compressedSize != compressed.length - HEADER_SIZE)
        {
            throw new IllegalArgumentException(
                    "rANS stream declares " + compressedSize + " compressed bytes, but has " + (compressed.length - HEADER_SIZE));
        }
        int rawSize = readInt();
        if(rawSize < 0)
        {
            throw new IllegalArgumentException("rANS stream declares negative raw size: " + rawSize);
        }

        byte[] out = new byte[rawSize];
        Arrays.fill(mContextFreqTotals, 0);
        switch(order)
        {
            case 0 ->
            {
                readContextFreqs(0, false);
                readStates();
                decodeOrder0(out);
            }
            case 1 ->
            {
                readOrder1Freqs();
                readStates();
                decodeOrder1(out);
            }
            default -> throw new IllegalArgumentException("unknown rANS order: " + order);
        }

        if(mInPos != compressed.length)
        {
            throw new IllegalArgumentException(
                    "rANS stream has " + (compressed.length - mInPos) + " bytes left after decoding");
        }
        for(int state : mStates)
        {
            if(state != STATE_LOWER_BOUND)
            {
                throw new IllegalArgumentException("rANS stream ends in invalid state: " + state);
            }
        }
        mIn = null;
        return out;
    }

    // Reads one frequency table per context. Contexts come in ascending order, with a run of consecutive contexts
    // stored as a count.
    private void readOrder1Freqs()
    {
        int runLength = 0;
        int context = readByte();
        do
        {
            readContextFreqs(context, true);
            int previousContext = context;
            if(runLength == 0 && context + 1 == peekByte())
            {
                context = readByte();
                runLength = readByte();
            }
            else if(runLength != 0)
            {
                --runLength;
                ++context;
            }
            else
            {
                context = readByte();
            }
            checkNextSymbol(previousContext, context);
        }
        while(context != 0);
    }

    // Reads one context's symbol frequencies and fills its slots. Symbols come in ascending order, with runs stored as
    // a count.
    private void readContextFreqs(int context, boolean isZeroFreqTotal)
    {
        int slotOffset = context * TOTAL_FREQ;
        int total = 0;
        int runLength = 0;
        int symbol = readByte();
        do
        {
            int freq = readByte();
            if(freq >= 128)
            {
                freq = ((freq & 127) << 8) | readByte();
            }
            // An order-1 frequency of 0 stands for the full total.
            if(isZeroFreqTotal && freq == 0)
            {
                freq = TOTAL_FREQ;
            }
            if(total + freq > TOTAL_FREQ)
            {
                throw new IllegalArgumentException("rANS frequencies for context " + context + " exceed " + TOTAL_FREQ);
            }

            for(int rangeOffset = 0; rangeOffset < freq; ++rangeOffset)
            {
                mSlotEntries[slotOffset + total + rangeOffset] = symbol | (rangeOffset << 8) | ((freq - 1) << 20);
            }
            total += freq;

            int previousSymbol = symbol;
            if(runLength == 0 && symbol + 1 == peekByte())
            {
                symbol = readByte();
                runLength = readByte();
            }
            else if(runLength != 0)
            {
                --runLength;
                ++symbol;
            }
            else
            {
                symbol = readByte();
            }
            checkNextSymbol(previousSymbol, symbol);
        }
        while(symbol != 0);
        mContextFreqTotals[context] = total;
    }

    private void readStates()
    {
        for(int lane = 0; lane < LANE_COUNT; ++lane)
        {
            int state = readInt();
            if(state < STATE_LOWER_BOUND)
            {
                throw new IllegalArgumentException("rANS stream starts in invalid state: " + state);
            }
            mStates[lane] = state;
        }
    }

    // The four lanes take turns, one symbol each.
    private void decodeOrder0(byte[] out)
    {
        for(int i = 0; i < out.length; ++i)
        {
            out[i] = (byte) decodeSymbol(i & (LANE_COUNT - 1), 0);
        }
    }

    // Each lane decodes its own quarter of the output, with its previous symbol as context. The last lane also decodes
    // the leftover bytes.
    private void decodeOrder1(byte[] out)
    {
        int laneSize = out.length / LANE_COUNT;
        int context0 = 0;
        int context1 = 0;
        int context2 = 0;
        int context3 = 0;
        for(int i = 0; i < laneSize; ++i)
        {
            context0 = decodeSymbol(0, context0);
            context1 = decodeSymbol(1, context1);
            context2 = decodeSymbol(2, context2);
            context3 = decodeSymbol(3, context3);
            out[i] = (byte) context0;
            out[laneSize + i] = (byte) context1;
            out[2 * laneSize + i] = (byte) context2;
            out[3 * laneSize + i] = (byte) context3;
        }
        for(int i = LANE_COUNT * laneSize; i < out.length; ++i)
        {
            context3 = decodeSymbol(3, context3);
            out[i] = (byte) context3;
        }
    }

    // Decodes the lane's next symbol, then refills the lane's state from the input until it is back in range.
    private int decodeSymbol(int lane, int context)
    {
        int state = mStates[lane];
        int slot = state & SLOT_MASK;
        if(slot >= mContextFreqTotals[context])
        {
            throw unassignedSlotError(slot, context);
        }

        int entry = mSlotEntries[context * TOTAL_FREQ + slot];
        int freq = (entry >>> 20) + 1;
        int rangeOffset = (entry >>> 8) & SLOT_MASK;
        state = freq * (state >>> FREQ_BITS) + rangeOffset;
        if(state < STATE_LOWER_BOUND)
        {
            byte[] in = mIn;
            int pos = mInPos;
            do
            {
                if(pos >= in.length)
                {
                    throw endsEarlyError(in.length);
                }
                state = (state << 8) | (in[pos++] & 0xFF);
            }
            while(state < STATE_LOWER_BOUND);
            mInPos = pos;
        }
        mStates[lane] = state;
        return entry & 0xFF;
    }

    private int readByte()
    {
        if(mInPos >= mIn.length)
        {
            throw endsEarlyError(mIn.length);
        }
        return mIn[mInPos++] & 0xFF;
    }

    private int peekByte()
    {
        if(mInPos >= mIn.length)
        {
            throw endsEarlyError(mIn.length);
        }
        return mIn[mInPos] & 0xFF;
    }

    private static IllegalArgumentException unassignedSlotError(int slot, int context)
    {
        return new IllegalArgumentException("rANS stream reaches unassigned frequency slot " + slot + " of context " + context);
    }

    private static IllegalArgumentException endsEarlyError(int streamLength)
    {
        return new IllegalArgumentException("rANS stream ends early at " + streamLength + " bytes");
    }

    private int readInt()
    {
        return readByte() | (readByte() << 8) | (readByte() << 16) | (readByte() << 24);
    }

    private static void checkNextSymbol(int previousSymbol, int symbol)
    {
        if(symbol != 0 && (symbol <= previousSymbol || symbol >= SYMBOL_COUNT))
        {
            throw new IllegalArgumentException(
                    "rANS frequency table has symbol " + symbol + " after " + previousSymbol + ", expected ascending symbols");
        }
    }
}
