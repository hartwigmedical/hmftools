package com.hartwig.hmftools.redux.duplicate;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_CHROMOSOME_NAME;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_CIGAR;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NO_POSITION;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_2;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.cloneSamRecord;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.createSamRecord;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.flipFirstInPair;
import static com.hartwig.hmftools.redux.ReduxConstants.DEFAULT_DUPLEX_UMI_DELIM;
import static com.hartwig.hmftools.redux.TestUtils.TEST_READ_BASES;
import static com.hartwig.hmftools.redux.TestUtils.TEST_READ_CIGAR;
import static com.hartwig.hmftools.redux.duplicate.UmiType.TWIST_DUPEX_DELIM;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertTrue;

import java.util.List;
import java.util.stream.Collectors;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.redux.common.ReadInfo;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

public class UmiPolyGDuplicatesTest
{
    @Test
    public void testPolyGMerging()
    {
        String umiIdPart1 = "A".repeat(7);
        String umiId1Part2 = "G".repeat(7);
        String umiId2Part2 = "C" + "G".repeat(6);

        // test 1: basic case where all mates are unmapped
        String readName1 = "READ_001:" + umiIdPart1 + DEFAULT_DUPLEX_UMI_DELIM + umiId1Part2;
        String readName2 = "READ_002:" + umiIdPart1 + DEFAULT_DUPLEX_UMI_DELIM + umiId2Part2;

        int readPosition = 1000;

        SAMRecord read1 = createSamRecord(
                readName1, CHR_1, readPosition, TEST_READ_BASES, TEST_READ_CIGAR, NO_CHROMOSOME_NAME, NO_POSITION,
                false, false, null, false, NO_CIGAR);
        read1.setMateUnmappedFlag(true);

        SAMRecord mate1 = createSamRecord(
                readName1, NO_CHROMOSOME_NAME, readPosition, TEST_READ_BASES, NO_CIGAR, CHR_1, readPosition,
                false, false, null, false, TEST_READ_CIGAR);
        flipFirstInPair(mate1);

        SAMRecord read2 = cloneSamRecord(read1, readName2);

        SAMRecord mate2 = cloneSamRecord(mate1, readName2);

        UmiConfig umiConfig = new UmiConfig(true, true, TWIST_DUPEX_DELIM, true, false);
        PolyGUmiMerger polyGUmiMerger = new PolyGUmiMerger(umiConfig);

        List<ReadInfo> singleFragments = formSingleFragments(List.of(read1, mate1, read2, mate2));

        List<DuplicateGroup> umiGroups = Lists.newArrayList();
        polyGUmiMerger.mergeGroups(umiGroups, singleFragments);

        assertEquals(2, umiGroups.size());
        assertTrue(singleFragments.isEmpty());

        DuplicateGroup duplicateGroup = findMatchingGroup(umiGroups, List.of(read1, read2), false);

        assertNotNull(duplicateGroup);
        assertFalse(duplicateGroup.polyGUnmapped());

        duplicateGroup = findMatchingGroup(umiGroups, List.of(mate1, mate2), true);

        assertNotNull(duplicateGroup);
        assertFalse(duplicateGroup.polyGUnmapped());

        // test 2: UMIs must have poly-G tail
        readName1 = "READ_001:" + umiIdPart1 + DEFAULT_DUPLEX_UMI_DELIM + "C".repeat(7);
        readName2 = "READ_002:" + umiIdPart1 + DEFAULT_DUPLEX_UMI_DELIM + "C".repeat(6) + "A";
        read1.setReadName(readName1);
        mate1.setReadName(readName1);
        read2.setReadName(readName2);
        mate2.setReadName(readName2);

        singleFragments = formSingleFragments(List.of(read1, mate1, read2, mate2));

        umiGroups = Lists.newArrayList();
        polyGUmiMerger.mergeGroups(umiGroups, singleFragments);

        assertEquals(0, umiGroups.size());
        assertEquals(4, singleFragments.size());

        // test 3: require unmapped reads to merge
        readName1 = "READ_001:" + umiIdPart1 + DEFAULT_DUPLEX_UMI_DELIM + umiId1Part2;
        readName2 = "READ_002:" + umiIdPart1 + DEFAULT_DUPLEX_UMI_DELIM + umiId2Part2;

        read1 = createSamRecord(
                readName1, CHR_1, readPosition, TEST_READ_BASES, TEST_READ_CIGAR, CHR_2, readPosition,
                false, false, null, false, TEST_READ_CIGAR);

        mate1 = createSamRecord(
                readName1, CHR_2, readPosition, TEST_READ_BASES, TEST_READ_CIGAR, CHR_1, readPosition,
                false, false, null, false, TEST_READ_CIGAR);
        flipFirstInPair(mate1);

        read2 = cloneSamRecord(read1, readName2);

        singleFragments = formSingleFragments(List.of(read1, read2));

        umiGroups = Lists.newArrayList();
        polyGUmiMerger.mergeGroups(umiGroups, singleFragments);

        assertEquals(0, umiGroups.size());
        assertEquals(2, singleFragments.size());


        // test 4: some reads unmapped, some mapped elsewhere, mark unmapped as duplicates
        read2 = createSamRecord(
                readName2, CHR_1, readPosition, TEST_READ_BASES, TEST_READ_CIGAR, NO_CHROMOSOME_NAME, NO_POSITION,
                false, false, null, false, NO_CIGAR);
        read2.setMateUnmappedFlag(true);

        mate2 = createSamRecord(
                readName2, NO_CHROMOSOME_NAME, readPosition, TEST_READ_BASES, NO_CIGAR, CHR_1, readPosition,
                false, false, null, false, TEST_READ_CIGAR);
        flipFirstInPair(mate2);

        singleFragments = formSingleFragments(List.of(read1, read2, mate2));

        umiGroups = Lists.newArrayList();
        polyGUmiMerger.mergeGroups(umiGroups, singleFragments);

        assertEquals(2, umiGroups.size());
        assertEquals(0, singleFragments.size());

        duplicateGroup = findMatchingGroup(umiGroups, List.of(read1, read2), false);

        assertNotNull(duplicateGroup);
        assertFalse(duplicateGroup.polyGUnmapped());

        // would be converted back to a single read
        duplicateGroup = findMatchingGroup(umiGroups, List.of(mate2), true);

        assertNotNull(duplicateGroup);
        assertTrue(duplicateGroup.polyGUnmapped());

        // test 5: do not merge R1 and R2 even if have poly-G tail
        readName1 = "READ_001:" + umiIdPart1 + DEFAULT_DUPLEX_UMI_DELIM + umiId1Part2;
        read1.setReadName(readName1);
        mate1.setReadName(readName1);

        String mateCigar = "1S99M";
        int matePosition = readPosition + 1;
        read1 = createSamRecord(
                readName1, CHR_1, readPosition, TEST_READ_BASES, TEST_READ_CIGAR, CHR_1, matePosition,
                false, false, null, false, mateCigar);

        mate1 = createSamRecord(
                readName1, CHR_1, matePosition, TEST_READ_BASES, mateCigar, CHR_1, readPosition,
                false, false, null, false, TEST_READ_CIGAR);
        flipFirstInPair(mate1);

        // these reads are just included to trigger presence of ummapped reads
        int readPosition2 = readPosition + 10;
        read2 = createSamRecord(
                readName2, CHR_1, readPosition2, TEST_READ_BASES, TEST_READ_CIGAR, NO_CHROMOSOME_NAME, NO_POSITION,
                false, false, null, false, NO_CIGAR);
        read2.setMateUnmappedFlag(true);

        mate2 = createSamRecord(
                readName2, NO_CHROMOSOME_NAME, readPosition2, TEST_READ_BASES, NO_CIGAR, CHR_1, readPosition2,
                false, false, null, false, TEST_READ_CIGAR);
        flipFirstInPair(mate2);

        singleFragments = formSingleFragments(List.of(read1, mate1, read2, mate2));

        umiGroups = Lists.newArrayList();
        polyGUmiMerger.mergeGroups(umiGroups, singleFragments);

        assertEquals(0, umiGroups.size());
        assertEquals(4, singleFragments.size());
    }

    @Test
    public void testPolyGMergingComplex()
    {
        // test 1: A has an unmapped read, B and C don't, and B and C have non-matching upper 5' positions so cannot be merged
        // in this case A will collapse with B but C will be kept distinct
        String umiIdPart1 = "A".repeat(7);
        String umiIdPart2 = "T".repeat(7);
        String umiIdPart2PolyG = "T".repeat(5) + "GG";

        // test 1: basic case where all mates are unmapped
        String readName1 = "READ_001:" + umiIdPart1 + DEFAULT_DUPLEX_UMI_DELIM + umiIdPart2PolyG;
        String readName2 = "READ_002:" + umiIdPart1 + DEFAULT_DUPLEX_UMI_DELIM + umiIdPart2;
        String readName3 = "READ_003:" + umiIdPart1 + DEFAULT_DUPLEX_UMI_DELIM + umiIdPart2;

        int lowerPosStart = 1000;

        SAMRecord readA = createSamRecord(
                readName1, CHR_1, lowerPosStart, TEST_READ_BASES, TEST_READ_CIGAR, NO_CHROMOSOME_NAME, NO_POSITION,
                false, false, null, false, NO_CIGAR);
        readA.setMateUnmappedFlag(true);

        SAMRecord readB = createSamRecord(
                readName2, CHR_1, lowerPosStart, TEST_READ_BASES, TEST_READ_CIGAR, CHR_1, 1200,
                false, false, null, true, TEST_READ_CIGAR);

        SAMRecord readC = createSamRecord(
                readName3, CHR_1, lowerPosStart, TEST_READ_BASES, TEST_READ_CIGAR, CHR_1, 1300,
                false, false, null, true, TEST_READ_CIGAR);

        UmiConfig umiConfig = new UmiConfig(true, true, TWIST_DUPEX_DELIM, true, false);
        PolyGUmiMerger polyGUmiMerger = new PolyGUmiMerger(umiConfig);

        List<ReadInfo> singleFragments = formSingleFragments(List.of(readA, readB, readC));

        List<DuplicateGroup> umiGroups = Lists.newArrayList();
        polyGUmiMerger.mergeGroups(umiGroups, singleFragments);

        assertEquals(1, umiGroups.size());
        assertEquals(1, singleFragments.size());

        DuplicateGroup duplicateGroup = findMatchingGroup(umiGroups, List.of(readA, readB), false);

        assertNotNull(duplicateGroup);
        assertEquals(readC, singleFragments.get(0).read());

        // test 2: ensure mapped R1s and R2s where only one is unmapped are collapsed

        SAMRecord unmappedMateA = createSamRecord(
                readName1, CHR_1, lowerPosStart, TEST_READ_BASES, NO_CIGAR, CHR_1, lowerPosStart,
                false, false, null, false, TEST_READ_CIGAR);
        unmappedMateA.setReadUnmappedFlag(true);

        SAMRecord mateB = createSamRecord(
                readName2, CHR_1, 1200, TEST_READ_BASES, TEST_READ_CIGAR, CHR_1, lowerPosStart,
                true, false, null, false, TEST_READ_CIGAR);

        singleFragments = formSingleFragments(List.of(unmappedMateA, mateB));

        umiGroups.clear();
        polyGUmiMerger.mergeGroups(umiGroups, singleFragments);

        assertEquals(1, umiGroups.size());
        assertTrue(singleFragments.isEmpty());

        duplicateGroup = findMatchingGroup(umiGroups, List.of(unmappedMateA, mateB), true);
        assertNotNull(duplicateGroup);
    }

    protected static DuplicateGroup findMatchingGroup(
            final List<DuplicateGroup> duplicateGroups, final List<SAMRecord> reads, boolean checkNonConsensus)
    {
        for(DuplicateGroup duplicateGroup : duplicateGroups)
        {
            if(reads.stream().allMatch(x -> duplicateGroup.reads().contains(x)))
                return duplicateGroup;

            if(checkNonConsensus)
            {
                if(reads.stream().allMatch(x -> duplicateGroup.allReads().contains(x)))
                    return duplicateGroup;
            }
        }

        return null;
    }

    private static List<ReadInfo> formSingleFragments(final List<SAMRecord> reads)
    {
        return reads.stream().map(x -> new ReadInfo(x, FragmentCoords.fromRead(x, true))).collect(Collectors.toList());
    }
}
