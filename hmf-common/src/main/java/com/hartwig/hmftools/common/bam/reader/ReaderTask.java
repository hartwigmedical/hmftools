package com.hartwig.hmftools.common.bam.reader;

import static java.lang.String.format;

import static com.hartwig.hmftools.common.perf.PerformanceCounter.secondsSinceNow;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;

import htsjdk.samtools.SAMRecord;

// BAM reader task, which reads a section of a BAM/CRAM.
public abstract sealed class ReaderTask implements Runnable permits BamUnmappedTask, BamIntervalsTask, CramContainerSpanTask
{
    private static final Logger LOGGER = LogManager.getLogger(ReaderTask.class);

    final ReaderRequest mRequest;
    private final String mDescription;

    ReaderTask(String description, ReaderRequest request)
    {
        mDescription = description;
        mRequest = request;
    }

    @Override
    public final void run()
    {
        long startTimeMs = System.currentTimeMillis();
        RecordCounts counts = new RecordCounts();
        read(mRequest.processorFactory().get(), counts);
        // Logging these numbers are particularly helpful for performance debugging.
        LOGGER.debug(
                "BAM reader task({}) decoded({}) requested({}) consumed({}) in {}s",
                mDescription, counts.mDecoded, counts.mRequested, counts.mConsumed, format("%.1f", secondsSinceNow(startTimeMs)));
    }

    abstract void read(ReaderTaskProcessor processor, RecordCounts counts);

    abstract boolean isRequested(SAMRecord record);

    // Determines if the record should go to the consumer function. Also counts the records.
    boolean shouldConsume(SAMRecord record, ReaderTaskProcessor processor, RecordCounts counts)
    {
        ++counts.mDecoded;
        if(!isRequested(record))
        {
            return false;
        }
        ++counts.mRequested;
        if(!processor.filterWithoutBaseQuals(record))
        {
            return false;
        }
        ++counts.mConsumed;
        return true;
    }

    void consume(SAMRecord record, ReaderTaskProcessor processor)
    {
        if(!mRequest.includeBaseQuals())
        {
            // Null the base quals to ensure consistency with the CRAM code path.
            record.setBaseQualities(SAMRecord.NULL_QUALS);
        }
        processor.consume(record);
    }
}
