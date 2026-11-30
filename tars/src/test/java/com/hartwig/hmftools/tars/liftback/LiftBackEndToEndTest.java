package com.hartwig.hmftools.tars.liftback;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.TX_CONTIG;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.pairedRecord;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.threeExonContig;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;

import java.util.ArrayList;
import java.util.List;

import com.hartwig.hmftools.common.genome.refgenome.RefGenomeInterface;
import com.hartwig.hmftools.tars.common.ContigEntry;
import com.hartwig.hmftools.tars.liftback.TarsTestFixtures.TestGenome;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryConfig;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryMerger;
import com.hartwig.hmftools.tars.liftback.overhang.OverhangGate;
import com.hartwig.hmftools.tars.liftback.select.AlignmentSelector;
import com.hartwig.hmftools.tars.liftback.translate.LiftedRecordBuilder;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

public class LiftBackEndToEndTest
{
    @Test
    public void testPairWithSupplementariesAndXaTakesEveryStep()
    {
        SAMRecord r1 = pairedRecord("pair", true, CHR_1, 150, "50M50S", false);
        r1.setMappingQuality(0);
        r1.setAttribute("XA", TX_CONTIG + ",+51,50M50S,0;" + TX_CONTIG + ",+56,50M50S,0;" + CHR_1 + ",+1650,50M50S,0;");
        r1.setAttribute("SA", CHR_1 + ",300,+,50S50M,0,0;");
        mate(r1, 350, true);

        SAMRecord r1Supplementary = pairedRecord("pair", true, CHR_1, 300, "50S50M", false);
        r1Supplementary.setSupplementaryAlignmentFlag(true);
        r1Supplementary.setMappingQuality(0);
        r1Supplementary.setAttribute("XA", TX_CONTIG + ",+101,50S50M,0;" + CHR_1 + ",+1800,50S50M,0;");
        r1Supplementary.setAttribute("SA", CHR_1 + ",150,+,50M50S,0,0;");
        mate(r1Supplementary, 350, true);

        SAMRecord r2 = pairedRecord("pair", false, CHR_1, 350, "50M50S", true);
        r2.setMappingQuality(0);
        r2.setAttribute("XA", TX_CONTIG + ",-151,50M50S,0;" + CHR_1 + ",-1200,50M50S,0;");
        r2.setAttribute("SA", CHR_1 + ",500,-,50S50M,0,0;");
        mate(r2, 150, false);

        SAMRecord r2Supplementary = pairedRecord("pair", false, CHR_1, 500, "50S50M", true);
        r2Supplementary.setSupplementaryAlignmentFlag(true);
        r2Supplementary.setMappingQuality(0);
        r2Supplementary.setAttribute("XA", TX_CONTIG + ",-201,50S50M,0;" + CHR_1 + ",-1400,50S50M,0;");
        r2Supplementary.setAttribute("SA", CHR_1 + ",350,-,50M50S,0,0;");
        mate(r2Supplementary, 150, false);

        List<SAMRecord> written = run(List.of(r1, r1Supplementary, r2, r2Supplementary));

        assertEquals(2, written.size());

        SAMRecord writtenR1 = written.get(0);
        assertEquals(150, writtenR1.getAlignmentStart());
        assertEquals("50M100N50M", writtenR1.getCigarString());
        assertEquals(0, writtenR1.getMappingQuality());
        assertEquals("1,+1650,50M50S,0;", writtenR1.getStringAttribute("XA"));
        assertNull(writtenR1.getStringAttribute("SA"));
        assertEquals(100, (int) writtenR1.getIntegerAttribute("AS"));
        assertEquals('+', writtenR1.getAttribute("XS"));
        assertEquals(350, writtenR1.getMateAlignmentStart());
        assertEquals(400, writtenR1.getInferredInsertSize());

        SAMRecord writtenR2 = written.get(1);
        assertEquals(350, writtenR2.getAlignmentStart());
        assertEquals("50M100N50M", writtenR2.getCigarString());
        assertEquals(0, writtenR2.getMappingQuality());
        assertEquals("1,-1200,50M50S,0;", writtenR2.getStringAttribute("XA"));
        assertNull(writtenR2.getStringAttribute("SA"));
        assertEquals(150, writtenR2.getMateAlignmentStart());
        assertEquals(-400, writtenR2.getInferredInsertSize());
    }

    private static void mate(final SAMRecord record, final int matePos, final boolean mateNegativeStrand)
    {
        record.setMateReferenceName(CHR_1);
        record.setMateAlignmentStart(matePos);
        record.setMateNegativeStrandFlag(mateNegativeStrand);
    }

    private static List<SAMRecord> run(final List<SAMRecord> group)
    {
        RefGenomeInterface ref = new TestGenome().with(CHR_1, 2000, 'A')
                .set(CHR_1, 200, "GT").set(CHR_1, 298, "AG")
                .set(CHR_1, 400, "GT").set(CHR_1, 498, "AG").asRefGenome();
        List<ContigEntry> contigs = List.of(threeExonContig());
        EnsemblAnnotationIndex annotation = EnsemblAnnotationIndex.fromContigEntries(contigs);

        LiftBackGroupProcessor processor = new LiftBackGroupProcessor(
                new LiftedRecordBuilder(contigs), new AlignmentSelector(annotation),
                new SupplementaryMerger(annotation, ref, new SupplementaryConfig(21, 1_000_000, 2, 5)),
                new OverhangGate(ref), new GenomicAlignmentScorer(ref), null);

        List<SAMRecord> written = new ArrayList<>();
        processor.processNameGroup(group, written::add);
        return written;
    }
}
