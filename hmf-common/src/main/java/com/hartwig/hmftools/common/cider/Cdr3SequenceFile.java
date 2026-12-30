package com.hartwig.hmftools.common.cider;

import static com.hartwig.hmftools.common.utils.file.FileDelimiters.ZIP_EXTENSION;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.List;
import java.util.NoSuchElementException;
import java.util.stream.Collectors;

import com.google.common.base.Strings;
import com.hartwig.hmftools.common.utils.file.DelimFileReader;

public class Cdr3SequenceFile
{
    public enum Column
    {
        cdr3Seq,
        cdr3AA,
        locus,
        filter,
        alignmentStatus,
        minHighQualBaseReads,
        assignedReads,
        inFrame,
        containsStop,
        vGene,
        dGene,
        jGene,
        SHMStatus
    }

    private static final String OLD_BLASTN_STATUS_COLUMN_NAME = "blastnStatus";
    private static final String UNZIPPED_FILE_EXTENSION = ".cider.vdj.tsv";
    private static final String FILE_EXTENSION = UNZIPPED_FILE_EXTENSION + ZIP_EXTENSION;

    public static String generateFilename(String basePath, String sample)
    {
        return basePath + File.separator + sample + FILE_EXTENSION;
    }

    public static String generateFilenameForReading(String basePath, String sample)
    {
        // For convenience, also allow reading the unzipped file.
        String zippedFilename = generateFilename(basePath, sample);
        String unzippedFilename = basePath + File.separator + sample + UNZIPPED_FILE_EXTENSION;
        if(Files.exists(Paths.get(zippedFilename)) || !Files.exists(Paths.get(unzippedFilename)))
        {
            return zippedFilename;
        }
        else
        {
            return unzippedFilename;
        }
    }

    public static List<Cdr3Sequence> read(final String filename)
    {
        try(DelimFileReader reader = new DelimFileReader(filename))
        {
            boolean hasShmStatus = reader.hasColumn(Column.SHMStatus);
            return reader.stream().map(row -> readRow(row, hasShmStatus)).collect(Collectors.toList());
        }
    }

    private static Cdr3Sequence readRow(final DelimFileReader.Row row, boolean hasShmStatus)
    {
        String blastnStatus;
        try
        {
            // Try old name first such that error message refers to new name if both fail
            blastnStatus = row.get(OLD_BLASTN_STATUS_COLUMN_NAME);
        }
        catch(NoSuchElementException exception)
        {
            blastnStatus = row.get(Column.alignmentStatus);
        }

        return new Cdr3Sequence(
                row.get(Column.cdr3Seq),
                row.get(Column.cdr3AA),
                row.get(Column.locus),
                row.get(Column.filter),
                blastnStatus,
                row.getInt(Column.minHighQualBaseReads),
                row.getInt(Column.assignedReads),
                Boolean.parseBoolean(row.get(Column.inFrame)),
                Boolean.parseBoolean(row.get(Column.containsStop)),
                Strings.emptyToNull(row.get(Column.vGene)),
                Strings.emptyToNull(row.get(Column.dGene)),
                Strings.emptyToNull(row.get(Column.jGene)),
                hasShmStatus ? Strings.emptyToNull(row.get(Column.SHMStatus)) : null);
    }
}
