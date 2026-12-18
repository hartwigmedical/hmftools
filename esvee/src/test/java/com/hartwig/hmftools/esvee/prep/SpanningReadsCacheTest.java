package com.hartwig.hmftools.esvee.prep;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_2;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_3;
import static com.hartwig.hmftools.esvee.TestUtils.createSamRecord;
import static com.hartwig.hmftools.esvee.TestUtils.readIdStr;
import static com.hartwig.hmftools.esvee.prep.ResultsWriter.filterReadGroup;
import static com.hartwig.hmftools.esvee.prep.TestUtils.PARTITION_SIZE;
import static com.hartwig.hmftools.esvee.prep.TestUtils.REGION_1;
import static com.hartwig.hmftools.esvee.prep.TestUtils.REGION_2;
import static com.hartwig.hmftools.esvee.prep.TestUtils.REGION_3;
import static com.hartwig.hmftools.esvee.prep.types.ReadType.CANDIDATE_SUPPORT;
import static com.hartwig.hmftools.esvee.prep.types.ReadType.JUNCTION;
import static com.hartwig.hmftools.esvee.prep.types.ReadType.NO_SUPPORT;
import static com.hartwig.hmftools.esvee.prep.types.ReadType.SUPPORT;

import static junit.framework.TestCase.assertEquals;
import static junit.framework.TestCase.assertFalse;
import static junit.framework.TestCase.assertNotNull;
import static junit.framework.TestCase.assertTrue;

import java.util.List;
import java.util.Map;

import com.google.common.collect.Maps;
import com.hartwig.hmftools.esvee.prep.types.ReadGroup;
import com.hartwig.hmftools.esvee.prep.types.PrepRead;
import com.hartwig.hmftools.esvee.prep.types.ReadType;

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

    /*
    private int getCachedReadsCount(final String readId)
    {
        return mSpanningReadCache.getCachedReadsCount(readId);
    }

    private boolean hasJunctionReadId(final String readId)
    {
        return mSpanningReadCache.junctionPartitionReadIdsMap().values().stream()
                .anyMatch(x -> x.contains(readId));
    }

    @Test
    public void testBasicReads()
    {
        int readId = 0;

        Map<String,ReadGroup> spanningGroupsMap = Maps.newHashMap();

        // test 1: 2 junction reads
        PrepRead read1 = PrepRead.from(createSamRecord(
                readIdStr(++readId), CHR_1, 800, CHR_1, 10800, true, false, ""));
        read1.setReadType(JUNCTION);

        ReadGroup readGroup = new ReadGroup(read1);
        readGroup.setPartitionCount(REGION_1, PARTITION_SIZE);
        assertEquals(2, readGroup.partitionCount());

        PrepRead read2 = PrepRead.from(createSamRecord(
                readIdStr(readId), CHR_1, 10800, CHR_1, 800, false, false, ""));
        read2.setReadType(JUNCTION);

        readGroup = new ReadGroup(read2);
        readGroup.setPartitionCount(REGION_2, PARTITION_SIZE);
        assertEquals(2, readGroup.partitionCount());

        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_1, spanningGroupsMap);
        assertEquals(0, getCachedReadsCount(null));
        assertFalse(hasJunctionReadId(readGroup.id()));

        spanningGroupsMap.clear();
        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_2, spanningGroupsMap);

        assertFalse(hasJunctionReadId(readGroup.id()));
        assertEquals(0, getCachedReadsCount(null));

        mSpanningReadCache.reset();

        // test 2: junction then a candidate read
        read1 = PrepRead.from(createSamRecord(
                readIdStr(++readId), CHR_1, 800, CHR_1, 10800, true, false, ""));
        read1.setReadType(JUNCTION);

        readGroup = new ReadGroup(read1);
        readGroup.setPartitionCount(REGION_1, PARTITION_SIZE);

        assertEquals(2, readGroup.partitionCount());

        spanningGroupsMap.clear();
        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_1, spanningGroupsMap);

        read2 = PrepRead.from(createSamRecord(
                readIdStr(readId), CHR_1, 10800, CHR_1, 800, false, false, ""));
        read2.setReadType(CANDIDATE_SUPPORT);

        readGroup = new ReadGroup(read2);
        readGroup.setPartitionCount(REGION_2, PARTITION_SIZE);

        spanningGroupsMap.clear();
        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_2, spanningGroupsMap);
        assertEquals(0, getCachedReadsCount(null));
        assertFalse(hasJunctionReadId(readGroup.id()));

        mSpanningReadCache.reset();


        // test 3: candidate then junction read
        read1 = PrepRead.from(createSamRecord(
                readIdStr(++readId), CHR_1, 800, CHR_1, 10800, true, false, ""));
        read1.setReadType(CANDIDATE_SUPPORT);

        readGroup = new ReadGroup(read1);
        readGroup.setPartitionCount(REGION_1, PARTITION_SIZE);

        assertEquals(2, readGroup.partitionCount());

        spanningGroupsMap.clear();
        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_1, spanningGroupsMap);
        assertEquals(1, getCachedReadsCount(null));
        assertFalse(hasJunctionReadId(readGroup.id()));

        read2 = PrepRead.from(createSamRecord(
                readIdStr(readId), CHR_1, 10800, CHR_1, 800, false, false, ""));
        read2.setReadType(ReadType.SUPPORT);

        readGroup = new ReadGroup(read2);
        readGroup.setPartitionCount(REGION_2, PARTITION_SIZE);

        spanningGroupsMap.clear();
        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_2, spanningGroupsMap);
        assertEquals(0, getCachedReadsCount(null));
        assertFalse(hasJunctionReadId(readGroup.id()));
        assertTrue(readGroup.reads().contains(read1));

        mSpanningReadCache.reset();


        // test 4: candidate then an empty partition clears out its cache
        read1 = PrepRead.from(createSamRecord(
                readIdStr(++readId), CHR_1, 800, CHR_1, 10800, true, false, ""));
        read1.setReadType(CANDIDATE_SUPPORT);

        readGroup = new ReadGroup(read1);
        readGroup.setPartitionCount(REGION_1, PARTITION_SIZE);

        spanningGroupsMap.clear();
        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_1, spanningGroupsMap);
        assertEquals(1, getCachedReadsCount(null));

        spanningGroupsMap.clear();
        mSpanningReadCache.processSpanningReadGroups(REGION_2, spanningGroupsMap);
        assertEquals(0, getCachedReadsCount(null));
    }

    @Test
    public void testCombinedGroupsSupplementary()
    {
        int readId = 0;

        Map<String, ReadGroup> spanningGroupsMap = Maps.newHashMap();

        // test1: 2 reads, one with a supp, spanning different partitions
        PrepRead read1 = PrepRead.from(createSamRecord(
                readIdStr(++readId), CHR_1, 800, CHR_1, 801, true, false, ""));

        PrepRead read2 = PrepRead.from(createSamRecord(
                readIdStr(readId), CHR_1, 801, CHR_1, 800, false, false, "1;10800;-;46S30M;255;0"));
        read2.setReadType(JUNCTION);

        ReadGroup readGroup = new ReadGroup(read1);
        readGroup.addRead(read2);
        readGroup.setPartitionCount(REGION_1, PARTITION_SIZE);
        assertEquals(2, readGroup.partitionCount());

        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_1, spanningGroupsMap);
        assertTrue(hasJunctionReadId(readGroup.id()));
        assertEquals(0, getCachedReadsCount(null));

        PrepRead read3 = PrepRead.from(createSamRecord(
                readIdStr(readId), CHR_1, 10800, CHR_1, 800, false, true, "1;801;-;46S30M;255;0"));
        read2.setReadType(CANDIDATE_SUPPORT);

        readGroup = new ReadGroup(read3);
        readGroup.setPartitionCount(REGION_2, PARTITION_SIZE);
        assertEquals(2, readGroup.partitionCount());

        spanningGroupsMap.clear();

        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_2, spanningGroupsMap);
        assertEquals(0, getCachedReadsCount(null));
        assertFalse(hasJunctionReadId(readGroup.id()));

        mSpanningReadCache.reset();
        spanningGroupsMap.clear();

        // test 2: a group spanning 3 partitions
        mSpanningReadCache.reset();
        spanningGroupsMap.clear();

        read1 = PrepRead.from(createSamRecord(
                readIdStr(++readId), CHR_1, 800, CHR_1, 10801, true, false, ""));
        read1.setReadType(CANDIDATE_SUPPORT);

        readGroup = new ReadGroup(read1);
        readGroup.setPartitionCount(REGION_1, PARTITION_SIZE);
        assertEquals(2, readGroup.partitionCount());

        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_1, spanningGroupsMap);
        assertEquals(1, getCachedReadsCount(null));

        read2 = PrepRead.from(createSamRecord(
                readIdStr(readId), CHR_1, 10801, CHR_1, 800, false, false, "1;20800;-;46S30M;255;0"));
        read2.setReadType(JUNCTION);

        readGroup = new ReadGroup(read2);
        readGroup.setPartitionCount(REGION_2, PARTITION_SIZE);
        assertEquals(3, readGroup.partitionCount());

        spanningGroupsMap.clear();
        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_2, spanningGroupsMap);
        assertEquals(0, getCachedReadsCount(null));
        assertTrue(hasJunctionReadId(readGroup.id()));  // keeps the junction id for expected reads
        assertTrue(readGroup.reads().contains(read1)); // has picked up the candidate

        // now the supplementary
        read3 = PrepRead.from(createSamRecord(
                readIdStr(readId), CHR_1, 20800, CHR_1, 800, false, true, "1;10801;-;46S30M;255;0"));
        read3.setReadType(CANDIDATE_SUPPORT);

        readGroup = new ReadGroup(read3);
        readGroup.setPartitionCount(REGION_3, PARTITION_SIZE);
        assertEquals(3, readGroup.partitionCount());

        spanningGroupsMap.clear();
        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_3, spanningGroupsMap);
        assertEquals(0, getCachedReadsCount(null));
        assertFalse(hasJunctionReadId(readGroup.id()));


        // test 3: a supplementary and a candidate, followed by the junction
        mSpanningReadCache.reset();
        spanningGroupsMap.clear();

        read1 = PrepRead.from(createSamRecord(
                readIdStr(++readId), CHR_1, 800, CHR_1, 10801, false, false, ""));
        read1.setReadType(CANDIDATE_SUPPORT);

        read2 = PrepRead.from(createSamRecord(
                readIdStr(readId), CHR_1, 801, CHR_1, 800, true, true, "1;10801;-;46S30M;255;0"));
        read2.setReadType(JUNCTION);

        readGroup = new ReadGroup(read1);
        readGroup.addRead(read2);
        readGroup.setPartitionCount(REGION_1, PARTITION_SIZE);
        assertEquals(2, readGroup.partitionCount());

        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_1, spanningGroupsMap);

        // group treated as a junction
        assertEquals(0, getCachedReadsCount(null));
        assertTrue(hasJunctionReadId(readGroup.id())); // doesn't know if the following read will be a junction

        // now the junction
        read3 = PrepRead.from(createSamRecord(
                readIdStr(readId), CHR_1, 10801, CHR_1, 800, true, false, "1;801;-;46S30M;255;0"));
        read3.setReadType(JUNCTION);

        readGroup = new ReadGroup(read3);
        readGroup.setPartitionCount(REGION_2, PARTITION_SIZE);
        assertEquals(2, readGroup.partitionCount());

        spanningGroupsMap.clear();
        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_2, spanningGroupsMap);
        assertEquals(0, getCachedReadsCount(null));
        assertFalse(hasJunctionReadId(readGroup.id()));
        assertEquals(1, readGroup.reads().size());


        // test 4: a supplementary and a candidate, followed by the junction
        mSpanningReadCache.reset();
        spanningGroupsMap.clear();

        read1 = PrepRead.from(createSamRecord(
                readIdStr(++readId), CHR_1, 800, CHR_1, 10801, false, false, ""));
        read1.setReadType(CANDIDATE_SUPPORT);

        read2 = PrepRead.from(createSamRecord(
                readIdStr(readId), CHR_1, 801, CHR_1, 800, true, true, "1;10801;-;46S30M;255;0"));
        read2.setReadType(JUNCTION);

        readGroup = new ReadGroup(read1);
        readGroup.addRead(read2);
        readGroup.setPartitionCount(REGION_1, PARTITION_SIZE);
        assertEquals(2, readGroup.partitionCount());

        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_1, spanningGroupsMap);

        // group treated as a junction
        assertEquals(0, getCachedReadsCount(null));
        assertTrue(hasJunctionReadId(readGroup.id())); // doesn't know if the following read will be a junction

        // now the junction
        read3 = PrepRead.from(createSamRecord(
                readIdStr(readId), CHR_1, 10801, CHR_1, 800, true, false, "1;801;-;46S30M;255;0"));
        read3.setReadType(JUNCTION);

        readGroup = new ReadGroup(read3);
        readGroup.setPartitionCount(REGION_2, PARTITION_SIZE);
        assertEquals(2, readGroup.partitionCount());

        spanningGroupsMap.clear();
        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_2, spanningGroupsMap);
        assertEquals(0, getCachedReadsCount(null));
        assertFalse(hasJunctionReadId(readGroup.id()));
        assertEquals(1, readGroup.reads().size());
    }


    @Test
    public void testCandidates2()
    {
        int readId = 0;

        Map<String, ReadGroup> spanningGroupsMap = Maps.newHashMap();

        // test1: 2 candidates, with the junction to come later on
        PrepRead read1 = PrepRead.from(createSamRecord(
                readIdStr(++readId), CHR_1, 800, CHR_1, 801, true, false, ""));
        read1.setReadType(CANDIDATE_SUPPORT);

        PrepRead read2 = PrepRead.from(createSamRecord(
                readIdStr(readId), CHR_1, 801, CHR_1, 800, false, true, "1;10800;-;46S30M;255;0"));
        read2.setReadType(CANDIDATE_SUPPORT);

        ReadGroup readGroup = new ReadGroup(read1);
        readGroup.addRead(read2);
        readGroup.setPartitionCount(REGION_1, PARTITION_SIZE);
        assertEquals(2, readGroup.partitionCount());

        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_1, spanningGroupsMap);
        assertEquals(2, getCachedReadsCount(null));

        // now the junction read
        PrepRead read3 = PrepRead.from(createSamRecord(
                readIdStr(readId), CHR_1, 10800, CHR_1, 800, false, true, "1;801;-;46S30M;255;0"));
        read3.setReadType(JUNCTION);

        readGroup = new ReadGroup(read3);
        readGroup.setPartitionCount(REGION_2, PARTITION_SIZE);
        assertEquals(2, readGroup.partitionCount());

        spanningGroupsMap.clear();

        spanningGroupsMap.put(readGroup.id(), readGroup);
        mSpanningReadCache.processSpanningReadGroups(REGION_2, spanningGroupsMap);
        assertEquals(0, getCachedReadsCount(null));
        assertEquals(3, readGroup.reads().size());
        assertFalse(hasJunctionReadId(readGroup.id()));
        assertFalse(ResultsWriter.filterReadGroup(readGroup));
    }
    */
}
