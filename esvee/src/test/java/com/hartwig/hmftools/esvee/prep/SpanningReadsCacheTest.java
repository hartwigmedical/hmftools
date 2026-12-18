package com.hartwig.hmftools.esvee.prep;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_2;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_3;
import static com.hartwig.hmftools.esvee.TestUtils.createSamRecord;
import static com.hartwig.hmftools.esvee.TestUtils.readIdStr;
import static com.hartwig.hmftools.esvee.prep.TestUtils.PARTITION_SIZE;
import static com.hartwig.hmftools.esvee.prep.types.ReadType.JUNCTION;
import static com.hartwig.hmftools.esvee.prep.types.ReadType.SUPPORT;

import static junit.framework.TestCase.assertEquals;
import static junit.framework.TestCase.assertFalse;
import static junit.framework.TestCase.assertNotNull;
import static junit.framework.TestCase.assertTrue;

import java.util.List;

import com.hartwig.hmftools.esvee.prep.types.ReadGroup;
import com.hartwig.hmftools.esvee.prep.types.PrepRead;

import org.junit.Test;

public class SpanningReadsCacheTest
{
    @Test
    public void testReadGroupsInfos()
    {
        int readId = 0;

        // test 1: simple read and mate
        PrepRead read = PrepRead.from(createSamRecord(
                readIdStr(++readId), CHR_1, 100, CHR_1, 1000, true, false, ""));
        read.setReadType(JUNCTION);

        ReadGroup readGroup = new ReadGroup(read);

        List<ReadInfo> readInfos = readGroup.deriveReadInfo();
        assertEquals(2, readInfos.size());
        assertFalse(readGroup.isComplete());
        assertEquals(1, readGroup.pendingReadCount());

        PrepRead mate = PrepRead.from(createSamRecord(
                read.id(), CHR_1, 1000, CHR_1, 100, false, false, ""));
        mate.setReadType(SUPPORT);

        readGroup.addRead(mate);

        readInfos = readGroup.deriveReadInfo();
        assertEquals(2, readInfos.size());
        assertTrue(readGroup.isComplete());
        assertEquals(0, readGroup.pendingReadCount());


        // test 2: read and mate both have supplementaries
        read = PrepRead.from(createSamRecord(
                readIdStr(++readId), CHR_1, 1000, CHR_1, 2000, true, false,
                "2;3000;-;50M50S;60;0"));

        read.setReadType(JUNCTION);

        readGroup = new ReadGroup(read);

        mate = PrepRead.from(createSamRecord(
                read.id(), CHR_1, 2000, CHR_1, 1000, false, false,
                "3;4000;-;50M50S;60;0"));

        readGroup.addRead(mate);

        readInfos = readGroup.deriveReadInfo();
        assertEquals(4, readInfos.size());
        assertFalse(readGroup.isComplete());
        assertEquals(2, readGroup.pendingReadCount());

        PrepRead supp2 = PrepRead.from(createSamRecord(
                read.id(), CHR_3, 4000, CHR_1, 1000, false, true,
                "1;2000;-;50M50S;60;0"));

        readGroup.addRead(supp2);

        assertFalse(readGroup.isComplete());
        assertEquals(1, readGroup.pendingReadCount());
        assertEquals(4, readGroup.deriveReadInfo().size());

        PrepRead supp1 = PrepRead.from(createSamRecord(
                read.id(), CHR_2, 3000, CHR_1, 2000, true, true,
                "1;1000;-;50M50S;60;0"));

        readGroup.addRead(supp1);

        assertTrue(readGroup.isComplete());
        assertEquals(0, readGroup.pendingReadCount());
        assertEquals(4, readGroup.deriveReadInfo().size());
    }

    @Test
    public void testSpanningReadCache()
    {
        SpanningReadCache spanningReadCache = new SpanningReadCache(new PrepConfig(PARTITION_SIZE));

        String readId = "READ_001";

        // test 1: basic pairing
        PrepRead read = PrepRead.from(createSamRecord(
                readId, CHR_1, 100, CHR_2, 1000, true, false, ""));

        ReadGroup readGroup = new ReadGroup(read);

        spanningReadCache.processSpanningReadGroups(List.of(readGroup));

        assertEquals(1, spanningReadCache.getCachedFragmentCount());

        PrepRead mate = PrepRead.from(createSamRecord(
                readId, CHR_2, 1000, CHR_1, 100, false, false, ""));

        readGroup = new ReadGroup(mate);

        spanningReadCache.processSpanningReadGroups(List.of(readGroup));

        assertEquals(0, spanningReadCache.getCachedFragmentCount());

        // test 2: withs supplementaries coming in batches
        readId = "READ_002";

        read = PrepRead.from(createSamRecord(
                readId, CHR_1, 1000, CHR_1, 2000, true, false,
                "2;3000;-;50M50S;60;0"));

        spanningReadCache.processSpanningReadGroups(List.of(new ReadGroup(read)));

        assertEquals(1, spanningReadCache.getCachedFragmentCount());

        mate = PrepRead.from(createSamRecord(
                read.id(), CHR_1, 2000, CHR_1, 1000, false, false,
                "3;4000;-;50M50S;60;0"));

        spanningReadCache.processSpanningReadGroups(List.of(new ReadGroup(mate)));

        assertEquals(1, spanningReadCache.getCachedFragmentCount());

        PrepRead supp1 = PrepRead.from(createSamRecord(
                read.id(), CHR_2, 3000, CHR_1, 2000, true, true,
                "1;1000;-;50M50S;60;0"));
        spanningReadCache.processSpanningReadGroups(List.of(new ReadGroup(supp1)));

        assertEquals(1, spanningReadCache.getCachedFragmentCount());

        CachedReadGroup cachedReadGroup = spanningReadCache.cachedReadGroups().get(readId);
        assertNotNull(cachedReadGroup);

        assertEquals(1, cachedReadGroup.pendingCount());

        PrepRead supp2 = PrepRead.from(createSamRecord(
                read.id(), CHR_3, 4000, CHR_1, 1000, false, true,
                "1;2000;-;50M50S;60;0"));

        spanningReadCache.processSpanningReadGroups(List.of(new ReadGroup(supp2)));

        assertEquals(0, spanningReadCache.getCachedFragmentCount());
    }

}
