package com.hartwig.hmftools.tars.liftback;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.nameGroupedHeader;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.pairedRecord;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.unpairedRecord;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.writeBam;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.util.ArrayList;
import java.util.Collection;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.BlockingQueue;
import java.util.concurrent.LinkedBlockingQueue;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.LongAdder;
import java.util.stream.Collectors;

import com.hartwig.hmftools.tars.liftback.BamShardSplitter.GroupBoundary;
import com.hartwig.hmftools.tars.liftback.BamShardSplitter.ShardRange;
import com.hartwig.hmftools.tars.liftback.BamShardSplitter.ShardRecordIterator;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;

public class ShardedChunkProducerTest
{
    @Rule
    public TemporaryFolder mFolder = new TemporaryFolder();

    private static SAMFileHeader header()
    {
        return nameGroupedHeader(new SAMSequenceRecord(CHR_1, 100_000));
    }

    private File writeNameGroupedBam(final SAMFileHeader header, final int fragments, final String filename)
            throws IOException
    {
        File bam = mFolder.newFile(filename);
        writeBam(bam, header, records(fragments));
        return bam;
    }

    private static List<SAMRecord> records(final int fragments)
    {
        List<SAMRecord> records = new ArrayList<>();
        for(int i = 0; i < fragments; ++i)
        {
            String name = String.format("frag%04d", i);
            SAMRecord first = pairedRecord(name, true, CHR_1, 100 + i, "10M", false);
            SAMRecord second = pairedRecord(name, false, CHR_1, 300 + i, "10M", true);
            first.setMateReferenceName(CHR_1);
            first.setMateAlignmentStart(300 + i);
            first.setMateNegativeStrandFlag(true);
            second.setMateReferenceName(CHR_1);
            second.setMateAlignmentStart(100 + i);
            for(SAMRecord record : List.of(first, second))
            {
                record.setReadString("ACGTACGTAC");
                record.setBaseQualityString("IIIIIIIIII");
                records.add(record);
            }
        }
        return records;
    }

    @Test
    public void testShardsCoverEveryRecordAndKeepNameGroupsWhole() throws IOException
    {
        SAMFileHeader header = header();

        // regression for the small-input EOF bug: a high shard count once produced EOF as a shard start.
        File smallBam = writeNameGroupedBam(header, 40, "small.bam");   // far fewer BGZF blocks than shardCount
        List<List<SAMRecord>> smallShards = readShards(smallBam, header, 64);
        assertWholeFragments(smallShards);
        assertEquals(samStrings(records(40)), samStrings(flatten(smallShards)));

        File multiBlockBam = writeNameGroupedBam(header, 5_000, "multi_block.bam");
        List<List<SAMRecord>> multiBlockShards = readShards(multiBlockBam, header, 8);
        assertTrue("fixture must exercise multiple BGZF shard boundaries", multiBlockShards.size() > 1);
        assertWholeFragments(multiBlockShards);
        assertEquals(samStrings(records(5_000)), samStrings(flatten(multiBlockShards)));

        List<SAMRecord> largeGroup = records(5_000);
        for(int i = 0; i < 4_000; ++i)
        {
            largeGroup.get(i).setReadName("largeGroup");
        }
        File largeGroupBam = mFolder.newFile("large_group.bam");
        writeBam(largeGroupBam, header, largeGroup);
        List<List<SAMRecord>> largeGroupShards = readShards(largeGroupBam, header, 16);
        assertTrue("fixture must have multiple shards", largeGroupShards.size() > 1);
        assertWholeFragments(largeGroupShards);
        assertEquals(samStrings(largeGroup), samStrings(flatten(largeGroupShards)));

        File singleShardBam = writeNameGroupedBam(header, 10, "single_shard.bam");
        List<ShardRange> singleShard = BamShardSplitter.computeSplits(singleShardBam, header, 1);
        assertEquals(1, singleShard.size());
        assertNull(singleShard.get(0).end());
    }

    @Test
    public void testShardEndingInsideRecordOrReadGroupFails() throws IOException
    {
        SAMFileHeader header = header();
        File bam = writeNameGroupedBam(header, 5_000, "shards.bam");
        ShardRange first = BamShardSplitter.computeSplits(bam, header, 8).get(0);

        ShardRange insideRecord = new ShardRange(first.startVptr(), new GroupBoundary(first.end().vptr() + 1, first.end().readName()));
        assertThrows(IllegalStateException.class, () -> readShard(bam, header, insideRecord));

        List<SAMRecord> firstShard = readShard(bam, header, first);
        String lastReadName = firstShard.get(firstShard.size() - 1).getReadName();
        ShardRange insideReadGroup = new ShardRange(first.startVptr(), new GroupBoundary(first.end().vptr(), lastReadName));
        assertThrows(IllegalStateException.class, () -> readShard(bam, header, insideReadGroup));
    }

    @Test
    public void testChunksEndAtNameBoundaries() throws InterruptedException
    {
        // three records per fragment against a target of 2 reads: every cut must wait for the name to change.
        List<SAMRecord> threePerFragment = new ArrayList<>();
        for(int fragment = 0; fragment < 5; ++fragment)
        {
            threePerFragment.add(unpairedRecord("frag" + fragment));
            threePerFragment.add(unpairedRecord("frag" + fragment));
            threePerFragment.add(unpairedRecord("frag" + fragment));
        }
        List<List<SAMRecord>> threePerFragmentChunks = chunk(threePerFragment, 2);
        assertWholeFragments(threePerFragmentChunks);
        assertEquals(threePerFragment, flatten(threePerFragmentChunks));

        List<SAMRecord> underTarget = List.of(unpairedRecord("a"), unpairedRecord("a"), unpairedRecord("b"));
        assertEquals(List.of(underTarget), chunk(underTarget, 5000));

        List<SAMRecord> oversizeFragment = new ArrayList<>();
        for(int i = 0; i < 10; ++i)
        {
            oversizeFragment.add(unpairedRecord("big"));
        }
        oversizeFragment.add(unpairedRecord("next"));
        List<List<SAMRecord>> oversizeFragmentChunks = chunk(oversizeFragment, 3);
        assertWholeFragments(oversizeFragmentChunks);
        assertEquals(10, oversizeFragmentChunks.get(0).size());
        assertEquals(oversizeFragment, flatten(oversizeFragmentChunks));

        assertTrue(chunk(List.of(), 2).isEmpty());
    }

    @Test
    public void testReadCounterIncludesTheFinalPartialChunk() throws Exception
    {
        List<SAMRecord> records = List.of(unpairedRecord("a"), unpairedRecord("a"), unpairedRecord("b"));
        BlockingQueue<List<SAMRecord>> queue = new LinkedBlockingQueue<>();
        LongAdder counter = new LongAdder();
        ShardedChunkProducer.streamChunks(records.iterator(), 2, queue, counter);

        assertEquals(3, counter.sum());
        assertEquals(records, flatten(queue));
    }

    @Test(timeout = 15_000)
    public void testProducerReadsEveryInputBamAndSignalsOnce() throws Exception
    {
        SAMFileHeader header = header();
        File firstBam = writeNameGroupedBam(header, 5_000, "lane_01.bam");
        File secondBam = writeNameGroupedBam(header, 30, "lane_02.bam");
        assertTrue("fixture must exercise multiple BGZF shard boundaries", BamShardSplitter.computeSplits(firstBam, header, 4).size() > 1);

        List<SAMRecord> expected = new ArrayList<>(records(5_000));
        expected.addAll(records(30));
        assertEquals(samStringCounts(expected), samStringCounts(produce(List.of(firstBam, secondBam))));
    }

    @Test(timeout = 15_000)
    public void testEmptyBamStillSignalsEveryWorker() throws Exception
    {
        File bam = writeNameGroupedBam(header(), 0, "empty.bam");
        assertTrue(produce(List.of(bam)).isEmpty());
    }

    @Test(expected = IllegalStateException.class)
    public void testFailedShardFailsTheProducer() throws Exception
    {
        // the BAM is cut inside a BGZF block, so the shard reader fails part way through and the producer must fail too
        File bam = writeNameGroupedBam(header(), 5_000, "truncated.bam");
        try(RandomAccessFile file = new RandomAccessFile(bam, "rw"))
        {
            file.setLength(file.length() / 2);
        }

        new ShardedChunkProducer(List.of(bam.getAbsolutePath()), new LinkedBlockingQueue<>(), 1, 8, 1).run();
    }

    private static List<List<SAMRecord>> readShards(final File bam, final SAMFileHeader header, final int shardCount)
            throws IOException
    {
        List<List<SAMRecord>> shards = new ArrayList<>();
        for(ShardRange range : BamShardSplitter.computeSplits(bam, header, shardCount))
        {
            shards.add(readShard(bam, header, range));
        }
        return shards;
    }

    private static List<SAMRecord> readShard(final File bam, final SAMFileHeader header, final ShardRange range)
            throws IOException
    {
        List<SAMRecord> records = new ArrayList<>();
        try(ShardRecordIterator iterator = new ShardRecordIterator(bam, header, range))
        {
            iterator.forEachRemaining(records::add);
        }
        return records;
    }

    private static List<List<SAMRecord>> chunk(final List<SAMRecord> records, final int targetReads) throws InterruptedException
    {
        BlockingQueue<List<SAMRecord>> queue = new LinkedBlockingQueue<>();
        ShardedChunkProducer.streamChunks(records.iterator(), targetReads, queue, new LongAdder());
        return new ArrayList<>(queue);
    }

    private static void assertWholeFragments(final List<List<SAMRecord>> chunks)
    {
        for(int i = 0; i + 1 < chunks.size(); ++i)
        {
            String lastName = chunks.get(i).get(chunks.get(i).size() - 1).getReadName();
            String nextName = chunks.get(i + 1).get(0).getReadName();
            assertTrue("fragment split across chunk boundary: " + lastName, !lastName.equals(nextName));
        }
    }

    private List<SAMRecord> produce(final List<File> bams) throws Exception
    {
        int workers = 2;
        BlockingQueue<List<SAMRecord>> queue = new LinkedBlockingQueue<>(2);
        ShardedChunkProducer producer = new ShardedChunkProducer(
                bams.stream().map(File::getAbsolutePath).collect(Collectors.toList()), queue, workers, 8, 4);
        producer.setDaemon(true);
        producer.start();

        int sentinels = 0;
        List<List<SAMRecord>> chunks = new ArrayList<>();
        while(sentinels < workers)
        {
            List<SAMRecord> chunk = queue.poll(5, TimeUnit.SECONDS);
            assertNotNull("producer did not deliver a chunk or end-of-stream", chunk);
            if(chunk == ShardedChunkProducer.END_OF_STREAM)
            {
                ++sentinels;
            }
            else
            {
                assertEquals("data after end-of-stream", 0, sentinels);
                assertFalse("empty data chunk", chunk.isEmpty());
                chunks.add(chunk);
            }
        }
        producer.join(5_000);

        assertFalse("producer did not terminate", producer.isAlive());
        assertEquals(workers, sentinels);
        assertTrue("unexpected chunks or end-of-stream markers", queue.isEmpty());

        for(List<SAMRecord> chunk : chunks)
        {
            for(int i = 0; i < chunk.size(); i += 2)
            {
                assertTrue("orphaned mate in chunk", i + 1 < chunk.size());
                assertEquals(chunk.get(i).getReadName(), chunk.get(i + 1).getReadName());
                assertTrue(chunk.get(i).getFirstOfPairFlag());
                assertTrue(chunk.get(i + 1).getSecondOfPairFlag());
            }
        }
        return flatten(chunks);
    }

    private static List<String> samStrings(final List<SAMRecord> records)
    {
        return records.stream().map(SAMRecord::getSAMString).collect(Collectors.toList());
    }

    private static Map<String, Integer> samStringCounts(final List<SAMRecord> records)
    {
        Map<String, Integer> counts = new HashMap<>();
        for(SAMRecord record : records)
        {
            counts.merge(record.getSAMString(), 1, Integer::sum);
        }
        return counts;
    }

    private static List<SAMRecord> flatten(final Collection<List<SAMRecord>> chunks)
    {
        List<SAMRecord> records = new ArrayList<>();
        for(List<SAMRecord> chunk : chunks)
        {
            records.addAll(chunk);
        }
        return records;
    }
}
