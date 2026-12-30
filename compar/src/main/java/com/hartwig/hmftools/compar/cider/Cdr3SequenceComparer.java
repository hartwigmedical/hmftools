package com.hartwig.hmftools.compar.cider;

import static java.lang.String.format;

import static com.hartwig.hmftools.compar.ComparConfig.CMP_LOGGER;
import static com.hartwig.hmftools.compar.FieldCheckCache.getOrMakeFieldCheck;
import static com.hartwig.hmftools.compar.common.CategoryType.CDR3_SEQUENCE;

import java.io.UncheckedIOException;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

import com.hartwig.hmftools.common.cider.Cdr3Sequence;
import com.hartwig.hmftools.common.cider.Cdr3SequenceFile;
import com.hartwig.hmftools.compar.ComparConfig;
import com.hartwig.hmftools.compar.ComparableItem;
import com.hartwig.hmftools.compar.ItemComparer;
import com.hartwig.hmftools.compar.common.CategoryType;
import com.hartwig.hmftools.compar.common.PipelineSourcePaths;
import com.hartwig.hmftools.compar.common.field.FieldCheck;
import com.hartwig.hmftools.compar.common.field.FieldInfo;

public class Cdr3SequenceComparer extends ItemComparer
{
    protected enum Fields
    {
        Filter,
        Locus,
        AssignedReads,
        MinHighQualBaseReads,
        VGene,
        DGene,
        JGene,
        SHMStatus;
    }

    private static final String DUPLICATE_FILTER = "DUPLICATE";

    public Cdr3SequenceComparer(final ComparConfig config, final Map<String, FieldCheck> fieldCheckMap)
    {
        super(config);

        for(Fields field : Fields.values())
        {
            mFields.add(new FieldInfo(field.toString(), getOrMakeFieldCheck(fieldCheckMap, field.toString()), null));
        }
    }

    @Override
    public CategoryType category()
    {
        return CDR3_SEQUENCE;
    }

    @Override
    public List<ComparableItem> loadFromFile(final String sampleId, final String germlineSampleId, final PipelineSourcePaths fileSources)
    {
        List<Cdr3Sequence> sequences;
        try
        {
            sequences = Cdr3SequenceFile.read(Cdr3SequenceFile.generateFilenameForReading(fileSources.Cider, sampleId));
        }
        catch(UncheckedIOException e)
        {
            CMP_LOGGER.warn("sample({}) failed to load cider VDJ sequence data: {}", sampleId, e.toString());
            return null;
        }

        return toItems(sequences);
    }

    List<ComparableItem> toItems(final List<Cdr3Sequence> sequences)
    {
        List<Cdr3Sequence> nonDuplicates = sequences.stream()
                .filter(s -> !Cdr3SequenceData.hasFilter(s, DUPLICATE_FILTER))
                .toList();

        long repeatedCount = nonDuplicates.stream()
                .collect(Collectors.groupingBy(Cdr3Sequence::cdr3Seq, Collectors.counting()))
                .values().stream()
                .filter(c -> c > 1)
                .count();

        if(repeatedCount > 0)
        {
            throw new IllegalStateException(format("%d CDR3 sequences have more than one non-duplicate row", repeatedCount));
        }

        return nonDuplicates.stream()
                .map(x -> (ComparableItem) new Cdr3SequenceData(x, mFields))
                .collect(Collectors.toList());
    }
}
