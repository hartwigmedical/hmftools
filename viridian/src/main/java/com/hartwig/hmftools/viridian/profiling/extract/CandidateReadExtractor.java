package com.hartwig.hmftools.viridian.profiling.extract;

import static com.hartwig.hmftools.common.perf.TaskExecutor.executeRunnables;

import java.io.BufferedOutputStream;
import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.List;

import com.hartwig.hmftools.common.bam.reader.ParallelBamReader;
import com.hartwig.hmftools.common.bam.reader.ReaderRequest;
import com.hartwig.hmftools.common.bam.reader.ReaderTaskProcessor;
import com.hartwig.hmftools.common.region.ChrBaseRegion;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;

// Extracts potentially viral reads from the tumor BAM and writes them to single-ended FASTA ready for alignment.
// Workers extract from disjoint regions in parallel. Each writes its own FASTA shard which is joined at the end.
public class CandidateReadExtractor
{
    private final String mRefGenomeFile; // required only for CRAM decode
    private final CandidateReadFilter mFilter;
    private final int mThreads;

    private static final Logger LOGGER = LogManager.getLogger(CandidateReadExtractor.class);

    public CandidateReadExtractor(String refGenomeFile, CandidateReadFilter filter, int threads)
    {
        mRefGenomeFile = refGenomeFile;
        mFilter = filter;
        mThreads = threads;
    }

    public void extract(String tumorBamFile, String outputFastaFile)
    {
        List<FastaPart> parts = new ArrayList<>();
        ThreadLocal<FastaPart> threadPart = ThreadLocal.withInitial(() ->
        {
            synchronized (parts)
            {
                FastaPart part = FastaPart.create(outputFastaFile, parts.size());
                parts.add(part);
                return part;
            }
        });

        try(ParallelBamReader bamReader = new ParallelBamReader(
                new File(tumorBamFile), new File(mRefGenomeFile), ValidationStringency.SILENT, CRAMReferenceRegion::new))
        {
            ReaderRequest request = new ReaderRequest(
                    candidateContigRegions(bamReader.header()), true, false, () -> new CandidateReadProcessor(mFilter, threadPart));

            boolean execSuccess = executeRunnables(bamReader.createTasks(request), mThreads);
            if(!execSuccess)
            {
                throw new RuntimeException("Candidate read extraction failed");
            }

            int candidateCount = joinFastaParts(parts, outputFastaFile);
            LOGGER.debug("Extracted {} candidate reads", candidateCount);
        }
        finally
        {
            synchronized (parts)
            {
                parts.forEach(FastaPart::discard);
            }
        }
    }

    private List<ChrBaseRegion> candidateContigRegions(SAMFileHeader header)
    {
        return header.getSequenceDictionary().getSequences().stream()
                .filter(sequence -> mFilter.isCandidateContig(sequence.getSequenceName()))
                .map(sequence -> new ChrBaseRegion(sequence.getSequenceName(), 1, sequence.getSequenceLength()))
                .toList();
    }

    private static int joinFastaParts(List<FastaPart> parts, String outputFastaFile)
    {
        LOGGER.debug("Joining {} candidate FASTA parts", parts.size());

        int candidateCount = 0;
        try(OutputStream out = new BufferedOutputStream(new FileOutputStream(outputFastaFile)))
        {
            for(FastaPart part : parts)
            {
                part.close();
                Files.copy(part.path(), out);
                candidateCount += part.readCount();
            }
        }
        catch(IOException e)
        {
            throw new RuntimeException("Failed to join candidate FASTA parts", e);
        }

        return candidateCount;
    }

    private record CandidateReadProcessor(CandidateReadFilter filter, ThreadLocal<FastaPart> threadPart) implements ReaderTaskProcessor
    {
        @Override
        public boolean filterWithoutBaseQuals(SAMRecord record)
        {
            return filter.isCandidateRecord(record);
        }

        @Override
        public void consume(SAMRecord record)
        {
            threadPart.get().add(record);
        }
    }
}
