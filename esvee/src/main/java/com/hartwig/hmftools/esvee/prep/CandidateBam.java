package com.hartwig.hmftools.esvee.prep;

import com.hartwig.hmftools.esvee.prep.types.PrepRead;
import com.hartwig.hmftools.esvee.prep.types.ReadGroup;

import htsjdk.samtools.SAMFileWriter;

public class CandidateBam
{
    private final String mBamFile;
    private final SAMFileWriter mWriter;
    private int mWrittenCount;

    public CandidateBam(final String bamFile, final SAMFileWriter writer)
    {
        mWriter = writer;
        mBamFile = bamFile;
        mWrittenCount = 0;
    }

    public String bamFile() { return mBamFile; }

    public int writtenCount() { return mWrittenCount; }

    public void close()
    {
        if(mWriter != null)
            mWriter.close();
    }

    public void writeCandidateReads(final ReadGroup readGroup)
    {
        if(mWriter == null)
            return;

        for(PrepRead read : readGroup.reads())
        {
            mWriter.addAlignment(read.record());
            ++mWrittenCount;
        }
    }
}
