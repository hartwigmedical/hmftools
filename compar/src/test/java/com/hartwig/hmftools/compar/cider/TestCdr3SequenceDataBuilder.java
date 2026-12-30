package com.hartwig.hmftools.compar.cider;

import java.util.Collections;
import java.util.function.Consumer;

import com.hartwig.hmftools.common.cider.Cdr3Sequence;
import com.hartwig.hmftools.compar.TestComparableItemBuilder;

public class TestCdr3SequenceDataBuilder
{
    public String cdr3Seq = "TGTGCGAGAGATCGGGGCTACTTTGACTACTGG";
    public String filter = "PASS";
    public String locus = "IGH";
    public int assignedReads = 20;
    public int minHighQualBaseReads = 10;
    public String vGene = "IGHV3-23*01";
    public String dGene = "IGHD3-10*01";
    public String jGene = "IGHJ4*02";
    public String shmStatus = "MUTATED";

    private static final Consumer<TestCdr3SequenceDataBuilder> ALTERNATE_INITIALIZER = b ->
    {
        b.cdr3Seq = "TGTGCCAGCAGTTTAGCGGGAGGGCCCTACGAGCAGTACTTC";
        b.filter = "PARTIAL";
        b.locus = "TRB";
        b.assignedReads = 30;
        b.minHighQualBaseReads = 15;
        b.vGene = "TRBV7-2*01";
        b.dGene = "TRBD2*01";
        b.jGene = "TRBJ2-7*01";
        b.shmStatus = "UNMUTATED";
    };

    public static final TestComparableItemBuilder<TestCdr3SequenceDataBuilder, Cdr3SequenceData> BUILDER =
            new TestComparableItemBuilder<>(TestCdr3SequenceDataBuilder::new, TestCdr3SequenceDataBuilder::build, ALTERNATE_INITIALIZER);

    public Cdr3Sequence buildSequence()
    {
        return new Cdr3Sequence(
                cdr3Seq, "", locus, filter, "", minHighQualBaseReads, assignedReads, true, false, vGene, dGene, jGene, shmStatus);
    }

    private Cdr3SequenceData build()
    {
        return new Cdr3SequenceData(buildSequence(), new Cdr3SequenceComparer(null, Collections.emptyMap()).fieldsList());
    }
}
