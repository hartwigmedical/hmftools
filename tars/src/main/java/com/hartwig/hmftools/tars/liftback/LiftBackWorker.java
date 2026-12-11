package com.hartwig.hmftools.tars.liftback;

import static com.hartwig.hmftools.tars.liftback.ShardedChunkProducer.END_OF_STREAM;

import java.io.File;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.BlockingQueue;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;

// Runs one LiftBackGroupProcessor on its own thread; TarsApplication starts one per thread.
//   - in: read chunks from ShardedChunkProducer, split here into read-name groups
//   - out: lifted records to its own unsorted shard BAM, concatenated and sorted by TarsApplication at the end
public class LiftBackWorker extends Thread
{
    private final BlockingQueue<List<SAMRecord>> mQueue;
    private final LiftBackGroupProcessor mProcessor;
    private final SAMFileWriter mShardWriter;

    public LiftBackWorker(
            final BlockingQueue<List<SAMRecord>> queue, final LiftBackResources resources,
            final SAMFileHeader header, final String shardBam)
    {
        mQueue = queue;
        mProcessor = resources.createProcessor();
        mShardWriter = new SAMFileWriterFactory().makeBAMWriter(header, false, new File(shardBam));
    }

    public LiftBackStats stats() { return mProcessor.stats(); }

    @Override
    public void run()
    {
        try
        {
            while(true)
            {
                List<SAMRecord> chunk = mQueue.take();
                if(chunk == END_OF_STREAM)
                {
                    break;
                }
                processChunk(chunk);
            }
        }
        catch(InterruptedException e)
        {
            throw new RuntimeException(e);
        }
        finally
        {
            mShardWriter.close();
        }
    }

    private void processChunk(final List<SAMRecord> chunk)
    {
        List<SAMRecord> group = new ArrayList<>();
        String currentName = null;

        for(SAMRecord record : chunk)
        {
            String name = record.getReadName();
            if(currentName != null && !name.equals(currentName))
            {
                mProcessor.processNameGroup(group, mShardWriter::addAlignment);
                group.clear();
            }
            group.add(record);
            currentName = name;
        }

        mProcessor.processNameGroup(group, mShardWriter::addAlignment);
    }
}
