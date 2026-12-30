package com.hartwig.hmftools.compar.cider;

import static com.hartwig.hmftools.compar.ComparTestUtil.assertSingleFieldMismatch;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;

import java.util.Collections;
import java.util.List;

import com.hartwig.hmftools.common.cider.Cdr3Sequence;
import com.hartwig.hmftools.compar.ComparConfig;
import com.hartwig.hmftools.compar.ComparableItem;
import com.hartwig.hmftools.compar.cider.Cdr3SequenceComparer.Fields;
import com.hartwig.hmftools.compar.common.MatchLevel;
import com.hartwig.hmftools.compar.common.MismatchType;

import org.junit.Test;

public class Cdr3SequenceComparerTest
{
    private static final String CDR3_SEQ_A = "TGTGCGAGAGATCGGGGCTACTTTGACTACTGG";
    private static final String CDR3_SEQ_B = "TGTGCCAGCAGTTTAGCGGGAGGGCCCTACGAGCAGTACTTC";

    private final Cdr3SequenceComparer mComparer = new Cdr3SequenceComparer(new ComparConfig(), Collections.emptyMap());

    @Test
    public void testToItems()
    {
        // DUPLICATE rows repeat the CDR3 sequence of a better supported row, so they are dropped.
        // Low quality rows are kept for DETAILED comparison.
        List<Cdr3Sequence> sequences = List.of(
                sequence(CDR3_SEQ_A, "PASS"),
                sequence(CDR3_SEQ_A, "PARTIAL;DUPLICATE"),
                sequence(CDR3_SEQ_B, "PARTIAL;MIN_LENGTH"));

        List<String> cdr3Seqs = mComparer.toItems(sequences).stream()
                .map(x -> ((Cdr3SequenceData) x).Cdr3Sequence.cdr3Seq())
                .toList();

        assertEquals(List.of(CDR3_SEQ_A, CDR3_SEQ_B), cdr3Seqs);
    }

    @Test
    public void testToItemsRepeatedCdr3Seq()
    {
        List<Cdr3Sequence> sequences = List.of(sequence(CDR3_SEQ_A, "PASS"), sequence(CDR3_SEQ_A, "PARTIAL"));

        assertThrows(IllegalStateException.class, () -> mComparer.toItems(sequences));
    }

    @Test
    public void testFindMismatchMissingGene()
    {
        ComparableItem withGene = TestCdr3SequenceDataBuilder.BUILDER.create();
        ComparableItem withoutGene = TestCdr3SequenceDataBuilder.BUILDER.create(b -> b.vGene = null);

        assertSingleFieldMismatch(mComparer, Fields.VGene.toString(), withGene, withoutGene, MatchLevel.DETAILED, MismatchType.VALUE);
    }

    private static Cdr3Sequence sequence(final String cdr3Seq, final String filter)
    {
        TestCdr3SequenceDataBuilder builder = new TestCdr3SequenceDataBuilder();
        builder.cdr3Seq = cdr3Seq;
        builder.filter = filter;
        return builder.buildSequence();
    }
}
