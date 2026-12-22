package com.hartwig.hmftools.redux.write;

import com.hartwig.hmftools.redux.bqr.BaseQualRecalibration;
import com.hartwig.hmftools.redux.jitter.MsJitterAnalyser;
import com.hartwig.hmftools.redux.ReduxConfig;

import org.jetbrains.annotations.Nullable;

import htsjdk.samtools.SAMRecord;

public class BamWriterNone extends BamWriterSync
{
    public BamWriterNone(
            final String filename, final ReduxConfig config, final ReadDataWriter readDataWriter,
            @Nullable final MsJitterAnalyser msJitterAnalyser, final BaseQualRecalibration bqr)
    {
        super(filename, config, readDataWriter, null, msJitterAnalyser, bqr);
    }

    public boolean isSorted() { return false; }

    public void onRegionInitialised(final String chromosome, int startPosition) {}
    public void onSetBoundaryPosition(int position, boolean isLower) {}
    public void onRegionComplete() {}

    @Override
    protected void writeRecord(final SAMRecord read) {}

    @Override
    public long unsortedWriteCount() { return 0; }

    @Override
    public void close() {}
}
