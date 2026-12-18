package com.hartwig.hmftools.common.bam.reader.benchmark;

import static java.lang.Math.min;

import java.util.ArrayList;
import java.util.List;
import java.util.Random;

import com.hartwig.hmftools.common.bam.reader.benchmark.ParallelBamReaderBenchmark.Scope;
import com.hartwig.hmftools.common.region.ChrBaseRegion;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMSequenceRecord;

// A scope's requests, in the order timed reads cycle through them. A lap reads each request once, so repeated data is always
// a whole pool apart. MAPPED requests are windows of the contigs. SMALL_REGIONS requests are small regions at a fixed length
// and density, one at a seeded random offset in each slot of the contigs. UNMAPPED has one request, the unmapped block.
record RequestPool(
        Scope scope,
        List<ChrBaseRegion> regions
)
{
    private static final int MAPPED_WINDOW_LENGTH = 10_000_000;
    // One per 32 kb is about 97,000 regions across a genome, like a large panel.
    private static final int SMALL_REGION_LENGTH = 1_000;
    private static final int SMALL_REGION_SLOT_LENGTH = 32_000;
    private static final long SMALL_REGION_SEED = 1;

    static RequestPool create(Scope scope, SAMFileHeader header, List<String> contigNames)
    {
        List<SAMSequenceRecord> contigs = findContigs(header, contigNames);
        List<ChrBaseRegion> regions = switch(scope)
        {
            case MAPPED -> windows(contigs);
            case SMALL_REGIONS -> smallRegions(contigs);
            case UNMAPPED -> List.of();
        };
        if(scope != Scope.UNMAPPED && regions.isEmpty())
        {
            throw new IllegalArgumentException(scope + " has no requests on contigs: " + contigNames);
        }
        return new RequestPool(scope, regions);
    }

    int size() { return scope == Scope.UNMAPPED ? 1 : regions.size(); }

    // Splits the first requests of the sequence into laps, each read as one selection. Every lap but the last is full.
    List<ReadSelection> laps(int requestCount)
    {
        List<ReadSelection> laps = new ArrayList<>();
        for(int lapStart = 0; lapStart < requestCount; lapStart += size())
        {
            int lapSize = min(size(), requestCount - lapStart);
            laps.add(scope == Scope.UNMAPPED
                    ? new ReadSelection(List.of(), true)
                    : new ReadSelection(regions.subList(0, lapSize), false));
        }
        return laps;
    }

    private static List<SAMSequenceRecord> findContigs(SAMFileHeader header, List<String> contigNames)
    {
        return contigNames.stream()
                .map(contig ->
                {
                    SAMSequenceRecord sequence = header.getSequence(contig);
                    if(sequence == null)
                    {
                        throw new IllegalArgumentException("contig not in BAM header: " + contig);
                    }
                    return sequence;
                })
                .toList();
    }

    private static List<ChrBaseRegion> windows(List<SAMSequenceRecord> contigs)
    {
        List<ChrBaseRegion> windows = new ArrayList<>();
        for(SAMSequenceRecord contig : contigs)
        {
            for(long start = 1; start <= contig.getSequenceLength(); start += MAPPED_WINDOW_LENGTH)
            {
                long end = min(start + MAPPED_WINDOW_LENGTH - 1, contig.getSequenceLength());
                windows.add(new ChrBaseRegion(contig.getSequenceName(), (int) start, (int) end));
            }
        }
        return windows;
    }

    private static List<ChrBaseRegion> smallRegions(List<SAMSequenceRecord> contigs)
    {
        Random random = new Random(SMALL_REGION_SEED);
        List<ChrBaseRegion> regions = new ArrayList<>();
        for(SAMSequenceRecord contig : contigs)
        {
            int slotCount = contig.getSequenceLength() / SMALL_REGION_SLOT_LENGTH;
            for(int slot = 0; slot < slotCount; ++slot)
            {
                int start = slot * SMALL_REGION_SLOT_LENGTH + 1 + random.nextInt(SMALL_REGION_SLOT_LENGTH - SMALL_REGION_LENGTH + 1);
                regions.add(new ChrBaseRegion(contig.getSequenceName(), start, start + SMALL_REGION_LENGTH - 1));
            }
        }
        return regions;
    }
}
