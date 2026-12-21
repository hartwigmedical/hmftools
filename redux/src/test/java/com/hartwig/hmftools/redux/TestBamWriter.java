package com.hartwig.hmftools.redux;

import java.util.List;

import com.google.common.annotations.VisibleForTesting;
import com.google.common.collect.Lists;
import com.hartwig.hmftools.redux.bqr.BaseQualRecalibration;
import com.hartwig.hmftools.redux.write.BamWriter;
import com.hartwig.hmftools.redux.write.BamWriterSync;
import com.hartwig.hmftools.redux.write.ReadDataWriter;

import htsjdk.samtools.SAMRecord;

public class TestBamWriter extends BamWriterSync
{
    public final List<SAMRecord> WrittenRecords;
    public String CurrentChromosome;
    public int CurrentPosLower;
    public int CurrentPosUpper;

    public TestBamWriter(final ReduxConfig config)
    {
        super("", config, new ReadDataWriter(config), null, null, new BaseQualRecalibration(config));

        WrittenRecords = Lists.newArrayList();
        CurrentPosUpper = 0;
        CurrentPosLower = 0;
        CurrentChromosome = "";
    }

    @Override
    public boolean isSorted() { return false; }

    @Override
    public long unsortedWriteCount() { return 0; }

    public void onRegionInitialised(final String chromosome, int startPosition)
    {
        CurrentPosLower = startPosition;
        CurrentChromosome = chromosome;
    }

    public void onSetBoundaryPosition(int position, boolean isLower)
    {
        if(isLower)
            CurrentPosLower = position;
        else
            CurrentPosUpper = position;
    }

    public void onRegionComplete() {}

    @Override
    protected void writeRecord(final SAMRecord read) { WrittenRecords.add(read); }

    public void close() {}

    @VisibleForTesting
    public void resetRecordWriteCounts()
    {
        mConsensusReadCount.set(0);
        mNonConsensusReadCount.set(0);
    }

}
