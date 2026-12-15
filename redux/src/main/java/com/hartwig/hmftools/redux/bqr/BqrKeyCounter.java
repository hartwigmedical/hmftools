package com.hartwig.hmftools.redux.bqr;

import com.hartwig.hmftools.common.redux.BqrKey;

public class BqrKeyCounter
{
    public final BqrKey Key;

    private long mCount;

    public BqrKeyCounter(final BqrKey key)
    {
        Key = key;
        mCount = 0;
    }

    public long count()
    {
        return mCount;
    }
    public void increment(long increment) { mCount += increment;}

    public byte ref() { return Key.Ref; }
    public byte alt()
    {
        return Key.Alt;
    }
}
