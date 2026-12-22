package com.hartwig.hmftools.redux.methyl;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_2;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.createSamRecord;
import static com.hartwig.hmftools.redux.TestUtils.READ_ID_GEN;
import static com.hartwig.hmftools.redux.methyl.MethylConstants.METHYL_UNCERTAIN;
import static com.hartwig.hmftools.redux.methyl.MethylUtils.calcMethylationLikelihood;

import static org.junit.Assert.assertEquals;

import com.hartwig.hmftools.common.genome.region.Orientation;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

public class MethylSiteTest
{
    @Test
    public void testSiteReadProcessing()
    {
        CpGSite site = new CpGSite(CHR_1, 100);

        int readPosition = 100;
        int matePos = 500;
        String readCigar = "10M";
        String otherBases = "A".repeat(10);
        String readBases = "CG" + otherBases;

        SAMRecord read = createSamRecord(
                READ_ID_GEN.nextId(), CHR_1, readPosition, readBases, readCigar,
                CHR_2, matePos, false, false, null, true, readCigar);

        site.processRead(read);
        assertEquals(1, site.totalForwardCount());
        assertEquals(1, site.refForwardCount());

        read.setReadNegativeStrandFlag(true);
        read.setMateNegativeStrandFlag(false);

        site.processRead(read);
        assertEquals(1, site.totalReverseCount());
        assertEquals(1, site.refReverseCount());

        readBases = "TG" + otherBases;

        read = createSamRecord(
                READ_ID_GEN.nextId(), CHR_1, readPosition, readBases, readCigar,
                CHR_2, matePos, false, false, null, true, readCigar);

        site.processRead(read);
        assertEquals(1, site.mutationCtoT().Count);
        assertEquals(37, site.mutationCtoT().averageBaseQual());

        readBases = "CA" + otherBases;

        read = createSamRecord(
                READ_ID_GEN.nextId(), CHR_1, readPosition, readBases, readCigar,
                CHR_2, matePos, false, false, null, true, readCigar);

        read.setReadNegativeStrandFlag(true);
        read.setMateNegativeStrandFlag(false);

        site.processRead(read);
        assertEquals(1, site.mutationGtoA().Count);

        // test mutations

        readBases = "TT" + otherBases;

        read = createSamRecord(
                READ_ID_GEN.nextId(), CHR_1, readPosition, readBases, readCigar,
                CHR_2, matePos, false, false, null, true, readCigar);

        site.processRead(read);
        assertEquals(1, site.otherMutations().size());

        MutationData mutation = site.otherMutations().get(0);
        assertEquals("TT", mutation.Alt);
        assertEquals(1, mutation.Count);
        assertEquals(Orientation.FORWARD, mutation.Orient);
    }

    @Test
    public void testMethylationLikelihood()
    {
        CpGSite site = new CpGSite(CHR_1, 100);

        byte highQual = (byte)40;
        site.addValues(10, 10, 5, 5, 5, 5, highQual);

        double likelihood = calcMethylationLikelihood(site);
        assertEquals(0.5, likelihood, 0.01);

        // low depth
        site.reset();

        site.addValues(9, 11, 5, 5, 5, 5, highQual);

        likelihood = calcMethylationLikelihood(site);
        assertEquals(METHYL_UNCERTAIN, likelihood, 0.01);

        site.reset();

        // insufficient methylation
        site.addValues(10, 10, 9, 10, 1, 0, highQual);

        likelihood = calcMethylationLikelihood(site);
        assertEquals(0, likelihood, 0.01);

        // again but by qual
        site.addValues(10, 10, 5, 6, 5, 4, (byte)20);

        likelihood = calcMethylationLikelihood(site);
        assertEquals(0, likelihood, 0.01);

        // alt rate
        site.reset();

        MutationData mutation = new MutationData("AT", Orientation.FORWARD);
        mutation.addCount(highQual);
        mutation.addCount(highQual);
        site.otherMutations().add(mutation);

        site.addValues(10, 10, 6, 8, 2, 2, highQual);

        likelihood = calcMethylationLikelihood(site);
        assertEquals(METHYL_UNCERTAIN, likelihood, 0.01);
    }
}
