package com.hartwig.hmftools.common.bam;

import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.UncheckedIOException;
import java.util.List;
import java.util.function.Predicate;

import com.google.common.collect.Lists;

import htsjdk.samtools.CRAMCRAIIndexer;
import htsjdk.samtools.SamFiles;
import htsjdk.samtools.cram.CRAIEntry;
import htsjdk.samtools.util.FileExtensions;

public record CramContainerSpan(List<Long> containerOffsets)
{
    public CramContainerSpan
    {
        if(containerOffsets.isEmpty())
        {
            throw new IllegalArgumentException("container span is empty");
        }
    }

    @Override
    public String toString()
    {
        return String.format("containers(%,d-%,d)", containerOffsets.get(0), containerOffsets.get(containerOffsets.size() - 1));
    }

    // Splits a CRAM file into a list of spans, using the CRAI file. Includes only regions which pass the filter.
    public static List<CramContainerSpan> split(File cramFile, Predicate<CRAIEntry> entryFilter, int containersPerSpan)
    {
        File indexFile = SamFiles.findIndex(cramFile);
        if(indexFile == null || !indexFile.getName().endsWith(FileExtensions.CRAM_INDEX))
        {
            throw new IllegalArgumentException("CRAM index must be a CRAI: " + cramFile);
        }

        List<CRAIEntry> entries;
        try(InputStream indexStream = new FileInputStream(indexFile))
        {
            entries = CRAMCRAIIndexer.readIndex(indexStream).getCRAIEntries();
        }
        catch(IOException e)
        {
            throw new UncheckedIOException("failed to read CRAM index: " + indexFile, e);
        }

        List<Long> containerOffsets = entries.stream()
                .filter(entryFilter)
                .map(CRAIEntry::getContainerStartByteOffset)
                .distinct()
                .sorted()
                .toList();
        return Lists.partition(containerOffsets, containersPerSpan).stream().map(CramContainerSpan::new).toList();
    }
}
