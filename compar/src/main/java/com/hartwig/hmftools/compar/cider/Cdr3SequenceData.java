package com.hartwig.hmftools.compar.cider;

import static java.lang.String.format;

import static com.hartwig.hmftools.compar.common.CategoryType.CDR3_SEQUENCE;

import java.util.Arrays;
import java.util.List;

import com.hartwig.hmftools.common.cider.Cdr3Sequence;
import com.hartwig.hmftools.compar.ComparableItem;
import com.hartwig.hmftools.compar.cider.Cdr3SequenceComparer.Fields;
import com.hartwig.hmftools.compar.common.CategoryType;
import com.hartwig.hmftools.compar.common.field.FieldInfo;

public class Cdr3SequenceData extends ComparableItem
{
    public final Cdr3Sequence Cdr3Sequence;

    private static final String PASS_FILTER = "PASS";
    private static final String FILTER_DELIM = ";";

    public Cdr3SequenceData(final Cdr3Sequence cdr3Sequence, final List<FieldInfo> fields)
    {
        Cdr3Sequence = cdr3Sequence;

        addStringValue(Fields.Filter.toString(), cdr3Sequence.filter(), fields);
        addStringValue(Fields.Locus.toString(), cdr3Sequence.locus(), fields);
        addIntValue(Fields.AssignedReads.toString(), cdr3Sequence.assignedReads(), fields);
        addIntValue(Fields.MinHighQualBaseReads.toString(), cdr3Sequence.minHighQualBaseReads(), fields);
        addStringValue(Fields.VGene.toString(), cdr3Sequence.vGene(), fields);
        addStringValue(Fields.DGene.toString(), cdr3Sequence.dGene(), fields);
        addStringValue(Fields.JGene.toString(), cdr3Sequence.jGene(), fields);
        addStringValue(Fields.SHMStatus.toString(), cdr3Sequence.shmStatus(), fields);
    }

    @Override
    public CategoryType category() { return CDR3_SEQUENCE; }

    @Override
    public String key()
    {
        return format("cdr3AA(%s) cdr3Seq(%s)", Cdr3Sequence.cdr3AA(), Cdr3Sequence.cdr3Seq());
    }

    @Override
    public boolean reportable()
    {
        return hasFilter(Cdr3Sequence, PASS_FILTER);
    }

    @Override
    public boolean matches(final ComparableItem other)
    {
        return Cdr3Sequence.cdr3Seq().equals(((Cdr3SequenceData) other).Cdr3Sequence.cdr3Seq());
    }

    @Override
    public String toString()
    {
        return format("cdr3AA(%s)", Cdr3Sequence.cdr3AA());
    }

    static boolean hasFilter(final Cdr3Sequence sequence, final String filter)
    {
        return Arrays.asList(sequence.filter().split(FILTER_DELIM)).contains(filter);
    }
}
