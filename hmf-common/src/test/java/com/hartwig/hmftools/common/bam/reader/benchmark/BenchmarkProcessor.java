package com.hartwig.hmftools.common.bam.reader.benchmark;

import java.util.List;

import com.hartwig.hmftools.common.bam.reader.ReaderTaskProcessor;
import com.hartwig.hmftools.common.bam.reader.benchmark.ParallelBamReaderBenchmark.BaseQualUse;
import com.hartwig.hmftools.common.bam.reader.benchmark.ParallelBamReaderBenchmark.RecordCounts;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.SAMRecord;

// The per-record work of one benchmark reader task. Both readers run this same code, so their timings compare like for like.
// Only PASSED_ONLY filters, before base quals are decoded. Its passed records are spread evenly through the file, decided by a
// hash of the read name and flags. ALWAYS and NEVER use every record, as tools that don't filter before base quals would.
class BenchmarkProcessor implements ReaderTaskProcessor
{
    private final BaseQualUse mBaseQualUse;
    private final double mPassFraction;

    private long mRequested;
    private long mPassed;
    private long mChecksum;

    BenchmarkProcessor(BaseQualUse baseQualUse, double passFraction)
    {
        mBaseQualUse = baseQualUse;
        mPassFraction = passFraction;
    }

    @Override
    public boolean filterWithoutBaseQuals(SAMRecord record)
    {
        ++mRequested;
        return mBaseQualUse != BaseQualUse.PASSED_ONLY || isPassed(record, mPassFraction);
    }

    @Override
    public void consume(SAMRecord record)
    {
        ++mPassed;
        mChecksum += recordChecksum(record, mBaseQualUse != BaseQualUse.NEVER);
    }

    static RecordCounts sumCounts(List<BenchmarkProcessor> processors)
    {
        return new RecordCounts(
                processors.stream().mapToLong(processor -> processor.mRequested).sum(),
                processors.stream().mapToLong(processor -> processor.mPassed).sum(),
                processors.stream().mapToLong(processor -> processor.mChecksum).sum());
    }

    static boolean isPassed(SAMRecord record, double passFraction)
    {
        long hash = mix64(((long) record.getReadName().hashCode() << 32) ^ record.getFlags());
        // top 53 bits as a uniform double in [0, 1)
        return (hash >>> 11) * 0x1.0p-53 < passFraction;
    }

    // Touches the fields a typical consumer uses. Summing per-record values makes the total independent of record order.
    private static long recordChecksum(SAMRecord record, boolean includeBaseQuals)
    {
        long checksum = record.getAlignmentStart() * 31L + record.getMappingQuality() * 7L + record.getFlags();
        for(CigarElement element : record.getCigar())
        {
            checksum = checksum * 31 + element.getLength() * 11L + element.getOperator().ordinal();
        }
        for(byte base : record.getReadBases())
        {
            checksum += base;
        }
        if(includeBaseQuals)
        {
            checksum += sumBaseQuals(record) * 13L;
        }
        return checksum;
    }

    private static int sumBaseQuals(SAMRecord record)
    {
        int sum = 0;
        for(byte qual : record.getBaseQualities())
        {
            sum += qual;
        }
        return sum;
    }

    // SplitMix64 finaliser, so that similar read names give unrelated hashes
    private static long mix64(long value)
    {
        long mixed = (value ^ (value >>> 30)) * 0xbf58476d1ce4e5b9L;
        mixed = (mixed ^ (mixed >>> 27)) * 0x94d049bb133111ebL;
        return mixed ^ (mixed >>> 31);
    }
}
