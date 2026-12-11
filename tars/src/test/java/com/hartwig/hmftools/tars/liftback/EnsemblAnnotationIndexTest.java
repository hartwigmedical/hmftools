package com.hartwig.hmftools.tars.liftback;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_2;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.List;

import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.tars.common.ContigEntry;

import org.junit.Test;

public class EnsemblAnnotationIndexTest
{
    @Test
    public void testContainsExon()
    {
        EnsemblAnnotationIndex annotationIndex = EnsemblAnnotationIndex.fromContigEntries(List.of(
                entry(CHR_1, 1, new int[] { 100, 200 }, new int[] { 300, 400 })));

        assertTrue(annotationIndex.containsExon(CHR_1, 100));
        assertTrue(annotationIndex.containsExon(CHR_1, 150));
        assertTrue(annotationIndex.containsExon(CHR_1, 200));
        assertTrue(annotationIndex.containsExon(CHR_1, 300));
        assertTrue(annotationIndex.containsExon(CHR_1, 400));

        assertFalse(annotationIndex.containsExon(CHR_1, 50));
        assertFalse(annotationIndex.containsExon(CHR_1, 250));
        assertFalse(annotationIndex.containsExon(CHR_1, 500));
        assertFalse(annotationIndex.containsExon(CHR_2, 150));
    }

    @Test
    public void testContainsAcrossOverlappingAndAbuttingIntervals()
    {
        EnsemblAnnotationIndex annotationIndex = EnsemblAnnotationIndex.fromContigEntries(List.of(
                entry(CHR_1, 1, new int[] { 100, 200 }, new int[] { 150, 300 }, new int[] { 301, 400 }, new int[] { 600, 700 })));

        assertTrue(annotationIndex.containsExon(CHR_1, 250));
        assertTrue(annotationIndex.containsExon(CHR_1, 301));
        assertTrue(annotationIndex.containsExon(CHR_1, 400));
        assertFalse(annotationIndex.containsExon(CHR_1, 401));
        assertFalse(annotationIndex.containsExon(CHR_1, 599));
        assertTrue(annotationIndex.containsExon(CHR_1, 700));

        // the merged span takes the union end, so the enclosing exon's tail past the nested exon's end stays contained
        EnsemblAnnotationIndex nestedIndex = EnsemblAnnotationIndex.fromContigEntries(List.of(
                entry(CHR_1, 1, new int[] { 100, 200 }, new int[] { 100, 150 })));
        assertTrue(nestedIndex.containsExon(CHR_1, 175));
        assertTrue(nestedIndex.containsExon(CHR_1, 200));
        assertFalse(nestedIndex.containsExon(CHR_1, 201));
    }

    @Test
    public void testJunctionsFromAdjacentExons()
    {
        EnsemblAnnotationIndex annotationIndex = EnsemblAnnotationIndex.fromContigEntries(List.of(
                entry(CHR_1, 1, new int[] { 1000, 1099 }, new int[] { 1500, 1599 }, new int[] { 2000, 2099 }),
                entry(CHR_1, 1, new int[] { 1000, 1099 }, new int[] { 1700, 1799 })));

        assertTrue(annotationIndex.containsJunction(new ChrBaseRegion(CHR_1, 1100, 1499)));
        assertTrue(annotationIndex.containsJunction(new ChrBaseRegion(CHR_1, 1600, 1999)));
        assertTrue(annotationIndex.containsJunction(new ChrBaseRegion(CHR_1, 1100, 1699)));
        assertFalse(annotationIndex.containsJunction(new ChrBaseRegion(CHR_1, 1100, 1999)));
        assertFalse(annotationIndex.containsJunction(new ChrBaseRegion(CHR_1, 1100, 1500)));
        assertFalse(annotationIndex.containsJunction(new ChrBaseRegion(CHR_2, 1100, 1499)));
        assertEquals(Orientation.FORWARD, annotationIndex.junctionStrand(new ChrBaseRegion(CHR_1, 1100, 1499)));
    }

    @Test
    public void testJunctionSharedByTwoTranscripts()
    {
        EnsemblAnnotationIndex sameStrand = EnsemblAnnotationIndex.fromContigEntries(List.of(
                entry(CHR_2, 1, new int[] { 100, 199 }, new int[] { 300, 399 }),
                entry(CHR_2, 1, new int[] { 100, 199 }, new int[] { 300, 399 })));
        assertEquals(Orientation.FORWARD, sameStrand.junctionStrand(new ChrBaseRegion(CHR_2, 200, 299)));

        EnsemblAnnotationIndex oppositeStrands = EnsemblAnnotationIndex.fromContigEntries(List.of(
                entry(CHR_2, 1, new int[] { 100, 199 }, new int[] { 300, 399 }),
                entry(CHR_2, -1, new int[] { 100, 199 }, new int[] { 300, 399 })));
        assertTrue(oppositeStrands.containsJunction(new ChrBaseRegion(CHR_2, 200, 299)));
        assertNull(oppositeStrands.junctionStrand(new ChrBaseRegion(CHR_2, 200, 299)));
    }

    private static ContigEntry entry(final String chromosome, final int strand, final int[]... exons)
    {
        List<BaseRegion> spans = new ArrayList<>();
        for(int[] exon : exons)
        {
            spans.add(new BaseRegion(exon[0], exon[1]));
        }
        return ContigEntry.annotationOnly("g", "gn", "tn", chromosome, strand, spans);
    }
}
