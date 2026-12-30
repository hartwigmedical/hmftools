package com.hartwig.hmftools.compar.cider;

import java.util.Collections;
import java.util.Map;

import com.hartwig.hmftools.common.cider.Cdr3Sequence;
import com.hartwig.hmftools.compar.ComparConfig;
import com.hartwig.hmftools.compar.ComparableItemTest;
import com.hartwig.hmftools.compar.cider.Cdr3SequenceComparer.Fields;

import org.junit.Before;

public class Cdr3SequenceDataTest extends ComparableItemTest<Cdr3SequenceData, Cdr3SequenceComparer, TestCdr3SequenceDataBuilder>
{
    @Before
    public void setUp()
    {
        comparer = new Cdr3SequenceComparer(new ComparConfig(), Collections.emptyMap());
        builder = TestCdr3SequenceDataBuilder.BUILDER;
        Cdr3Sequence alternate = builder.createWithAlternateDefaults().Cdr3Sequence;
        fieldToAlternateValueInitializer = Map.of(
                Fields.Locus.toString(), b -> b.locus = alternate.locus(),
                Fields.AssignedReads.toString(), b -> b.assignedReads = alternate.assignedReads(),
                Fields.MinHighQualBaseReads.toString(), b -> b.minHighQualBaseReads = alternate.minHighQualBaseReads(),
                Fields.VGene.toString(), b -> b.vGene = alternate.vGene(),
                Fields.DGene.toString(), b -> b.dGene = alternate.dGene(),
                Fields.JGene.toString(), b -> b.jGene = alternate.jGene(),
                Fields.SHMStatus.toString(), b -> b.shmStatus = alternate.shmStatus());
        nameToAlternateIndexInitializer = Map.of("cdr3Seq", b -> b.cdr3Seq = alternate.cdr3Seq());
        reportabilityFieldToFalseReportabilityInitializer = Map.of(Fields.Filter.toString(), b -> b.filter = alternate.filter());
        nameToNonPassInitializer = Collections.emptyMap();
    }
}
