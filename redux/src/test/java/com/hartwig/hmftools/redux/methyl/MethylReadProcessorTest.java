package com.hartwig.hmftools.redux.methyl;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_2;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.createSamRecord;
import static com.hartwig.hmftools.redux.TestUtils.READ_ID_GEN;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.util.List;

import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.common.test.MockRefGenome;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

public class MethylReadProcessorTest
{
    @Test
    public void testMethylReadProcessor()
    {
        MockRefGenome refGenome = new MockRefGenome(true);
        String refBasesSegment = "A".repeat(25) + "CG" + "A".repeat(23); // 50--base segment with 1 site in each block

        String refBases = refBasesSegment.repeat(6); // positions 1 -> 300
        refBases += "A".repeat(100);

        refGenome.RefGenomeMap.put(CHR_1, refBases);

        int readPosition = 1;
        int readLength = 50;
        int matePos = 500;
        String readCigar = "50M";
        String readBases = refBases.substring(readPosition, readPosition + readLength);

        SAMRecord read = createSamRecord(
                READ_ID_GEN.nextId(), CHR_1, readPosition, readBases, readCigar,
                CHR_2, matePos, false, false, null, true, readCigar);

        MethylRegionProcessor regionProcessor = new MethylRegionProcessor(refGenome, true);
        regionProcessor.setupRegion(new ChrBaseRegion(CHR_1, 1, 300));

        assertEquals(6, regionProcessor.sites().size());

        assertTrue(regionProcessor.readCoversSite(read));
        regionProcessor.processRead(read);
        List<SAMRecord> purgedReads = regionProcessor.updateLowerReadPosition(read.getAlignmentStart());
        assertEquals(0, purgedReads.size());

        assertEquals(1, regionProcessor.cachedReadCount());

        readPosition = 30;
        readBases = refBases.substring(readPosition, readPosition + readLength);

        read = createSamRecord(
                READ_ID_GEN.nextId(), CHR_1, readPosition, readBases, readCigar,
                CHR_2, matePos, false, false, null, true, readCigar);

        assertTrue(regionProcessor.readCoversSite(read));
        regionProcessor.processRead(read);
        purgedReads = regionProcessor.updateLowerReadPosition(read.getAlignmentStart());
        assertEquals(0, purgedReads.size());

        assertEquals(2, regionProcessor.cachedReadCount());

        readPosition = 60;
        readBases = refBases.substring(readPosition, readPosition + readLength);

        read = createSamRecord(
                READ_ID_GEN.nextId(), CHR_1, readPosition, readBases, readCigar,
                CHR_2, matePos, false, false, null, true, readCigar);

        regionProcessor.processRead(read);
        purgedReads = regionProcessor.updateLowerReadPosition(read.getAlignmentStart());
        assertEquals(1, purgedReads.size());

        assertEquals(2, regionProcessor.cachedReadCount());

        // same reads again
        for(int i = 0; i < 5; ++i)
        {
            regionProcessor.processRead(read);
        }

        purgedReads = regionProcessor.updateLowerReadPosition(read.getAlignmentStart());
        assertTrue(purgedReads.isEmpty());

        assertEquals(7, regionProcessor.cachedReadCount());

        // move past 2 sites now
        readPosition = 150;
        readBases = refBases.substring(readPosition, readPosition + readLength);

        read = createSamRecord(
                READ_ID_GEN.nextId(), CHR_1, readPosition, readBases, readCigar,
                CHR_2, matePos, false, false, null, true, readCigar);

        regionProcessor.processRead(read);
        purgedReads = regionProcessor.updateLowerReadPosition(read.getAlignmentStart());

        assertEquals(7, purgedReads.size());

        assertEquals(1, regionProcessor.cachedReadCount());
        assertEquals(3, regionProcessor.sites().size());

        readPosition = 250;
        readBases = refBases.substring(readPosition, readPosition + readLength);

        read = createSamRecord(
                READ_ID_GEN.nextId(), CHR_1, readPosition, readBases, readCigar,
                CHR_2, matePos, false, false, null, true, readCigar);

        for(int i = 0; i < 5; ++i)
        {
            regionProcessor.processRead(read);
        }

        purgedReads = regionProcessor.updateLowerReadPosition(read.getAlignmentStart());
        assertEquals(1, purgedReads.size());

        assertEquals(5, regionProcessor.cachedReadCount());

        // a final region flush
        purgedReads = regionProcessor.flushReads();
        assertEquals(5, purgedReads.size());

        assertEquals(0, regionProcessor.cachedReadCount());
        assertEquals(0, regionProcessor.sites().size());
    }
}
