package com.hartwig.hmftools.common.bam.reader;

import static com.hartwig.hmftools.common.bam.reader.ReaderTasks.isStartInIntervals;

import java.util.ArrayList;
import java.util.List;

import com.hartwig.hmftools.common.bam.reader.CramContainerReader.RecordsWithoutBaseQuals;

import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.cram.structure.Container;

// Reads the records in the given CRAM containers that satisfy the request. Handles mapped and unmapped records.
// Only for CRAM. Optimised for faster CRAM decode.
final class CramContainerSpanTask extends ReaderTask
{
    private final List<CramContainer> mContainers;
    private final List<QueryInterval> mIntervals;
    private final ThreadReaders mThreadReaders;

    CramContainerSpanTask(List<CramContainer> containers, String description, ReaderRequest request, ThreadReaders threadReaders)
    {
        super(description, request);
        mContainers = containers;
        mIntervals = containers.stream().flatMap(container -> container.intervals().stream()).distinct().sorted().toList();
        mThreadReaders = threadReaders;
    }

    // Filters each container's records before filling base quals, so only consumed records get them.
    @Override
    void read(ReaderTaskProcessor processor, RecordCounts counts)
    {
        CramContainerReader cramReader = mThreadReaders.get().cramReader();
        for(CramContainer cramContainer : mContainers)
        {
            Container container = cramReader.readContainer(cramContainer);
            RecordsWithoutBaseQuals recordsWithoutBaseQuals = cramReader.decodeWithoutBaseQuals(container);
            List<SAMRecord> records = recordsWithoutBaseQuals != null ? recordsWithoutBaseQuals.records() : cramReader.decode(container);
            List<Integer> consumeIndices = new ArrayList<>();
            for(int i = 0; i < records.size(); ++i)
            {
                if(shouldConsume(records.get(i), processor, counts))
                {
                    consumeIndices.add(i);
                }
            }

            if(mRequest.includeBaseQuals() && recordsWithoutBaseQuals != null && !consumeIndices.isEmpty())
            {
                cramReader.fillBaseQuals(recordsWithoutBaseQuals, consumeIndices);
            }
            for(int i : consumeIndices)
            {
                consume(records.get(i), processor);
            }
        }
    }

    @Override
    boolean isRequested(SAMRecord record)
    {
        if(record.getReferenceIndex() == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX)
        {
            return mRequest.includeUnmapped();
        }
        else
        {
            return isStartInIntervals(record, mIntervals);
        }
    }
}
