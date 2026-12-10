package com.hartwig.hmftools.tars.liftback.translate;

import static com.hartwig.hmftools.common.bam.CigarUtils.cigarFromStr;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NUM_MUTATONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.genome.region.Orientation.FORWARD;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_2;
import static com.hartwig.hmftools.common.test.SamRecordTestUtils.createSamRecordUnpaired;
import static com.hartwig.hmftools.tars.common.TarsConstants.TRANSCRIPT_CONTIG_SUFFIX;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertThrows;

import java.util.List;

import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.tars.common.ContigEntry;
import com.hartwig.hmftools.tars.liftback.LiftedAlignment;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

// threeExonContig(), used by most tests below, maps packed contig coordinates to the genome as:
//
//   contig 1..100   -> exon1  chr1 100..199   (100 bp)
//   contig 101..200 -> exon2  chr1 300..399   (100 bp)
//   contig 201..250 -> exon3  chr1 500..549   ( 50 bp)
//   introns (implied as N on lift): 200..299 (100 bp) and 400..499 (100 bp)
//
// A contig position lifts to genomic = exon.start + (contigPos - exon.contigStart).
public class AlignmentLifterTest
{
    private static final String TX_CONTIG = CHR_1 + TRANSCRIPT_CONTIG_SUFFIX;

    private final AlignmentLifter mLifter = new AlignmentLifter(List.of(threeExonContig()));

    @Test
    public void testReadWithinOneExon()
    {
        LiftedAlignment firstExon = mLifter.liftAlignmentToGenomicCoords(TX_CONTIG, 1, "50M", 0, true);
        assertEquals(new LiftedAlignment(CHR_1, 100, "50M", 0, true, true, FORWARD), firstExon);

        LiftedAlignment lastExon = mLifter.liftAlignmentToGenomicCoords(TX_CONTIG, 201, "30M", 0, true);
        assertEquals(new LiftedAlignment(CHR_1, 500, "30M", 0, true, true, FORWARD), lastExon);

        // guards against a spurious trailing N
        LiftedAlignment fillsFirstExon = mLifter.liftAlignmentToGenomicCoords(TX_CONTIG, 1, "100M", 0, true);
        assertEquals(new LiftedAlignment(CHR_1, 100, "100M", 0, true, true, FORWARD), fillsFirstExon);

        LiftedAlignment lastBaseOfContig = mLifter.liftAlignmentToGenomicCoords(TX_CONTIG, 250, "1M", 0, true);
        assertEquals(new LiftedAlignment(CHR_1, 549, "1M", 0, true, true, FORWARD), lastBaseOfContig);

        LiftedAlignment insertion = mLifter.liftAlignmentToGenomicCoords(TX_CONTIG, 1, "30M5I20M", 0, true);
        assertEquals(new LiftedAlignment(CHR_1, 100, "30M5I20M", 0, true, true, FORWARD), insertion);

        LiftedAlignment deletion = mLifter.liftAlignmentToGenomicCoords(TX_CONTIG, 1, "30M5D20M", 0, true);
        assertEquals(new LiftedAlignment(CHR_1, 100, "30M5D20M", 0, true, true, FORWARD), deletion);
    }

    @Test
    public void testReadCrossingJunctions()
    {
        // contig 51..150 spans the exon1/exon2 boundary: 50 bp of exon1 from chr1 150, then intron1 as 100N, then 50 bp of exon2.
        LiftedAlignment oneJunction = mLifter.liftAlignmentToGenomicCoords(TX_CONTIG, 51, "100M", 0, true);
        assertEquals(new LiftedAlignment(CHR_1, 150, "50M100N50M", 0, true, true, FORWARD), oneJunction);

        // contig 91..220 spans both boundaries: 10 bp of exon1 from chr1 190, intron1 100N, all of exon2, intron2 100N, 20 bp of exon3.
        LiftedAlignment twoJunctions = mLifter.liftAlignmentToGenomicCoords(TX_CONTIG, 91, "130M", 0, true);
        assertEquals(new LiftedAlignment(CHR_1, 190, "10M100N100M100N20M", 0, true, true, FORWARD), twoJunctions);

        // a leading soft-clip does not shift the genomic start; both clips survive the lift.
        LiftedAlignment softClips = mLifter.liftAlignmentToGenomicCoords(TX_CONTIG, 51, "10S100M10S", 0, true);
        assertEquals(new LiftedAlignment(CHR_1, 150, "10S50M100N50M10S", 0, true, true, FORWARD), softClips);

        LiftedAlignment deletionAtJunction = mLifter.liftAlignmentToGenomicCoords(TX_CONTIG, 91, "10M5D5M", 0, true);
        assertEquals(new LiftedAlignment(CHR_1, 190, "10M100N5D5M", 0, true, true, FORWARD), deletionAtJunction);
    }

    @Test
    public void testContiguousSpansEmitNoZeroLengthIntron()
    {
        // adjacent spans imply no intron, so no 0-length N element is emitted
        ContigEntry contiguous = new ContigEntry(
                new ChrBaseRegion(TX_CONTIG, 1, 100), "G", "X", "T", CHR_1, 1,
                List.of(new BaseRegion(100, 149), new BaseRegion(150, 199)));

        LiftedAlignment lifted = new AlignmentLifter(List.of(contiguous)).liftAlignmentToGenomicCoords(TX_CONTIG, 1, "100M", 0, true);
        assertEquals(new LiftedAlignment(CHR_1, 100, "100M", 0, true, true, FORWARD), lifted);
    }

    @Test
    public void testOverhangPastTranscriptEndsBecomesSoftClip()
    {
        // pos 0 is one base before contigStart.
        LiftedAlignment leading = mLifter.liftAlignmentToGenomicCoords(TX_CONTIG, 0, "10M", 0, true);
        assertEquals(new LiftedAlignment(CHR_1, 100, "1S9M", 0, true, true, FORWARD), leading);

        // only 20 bp remain to contigEnd(250), so the 30 bp overhang past the last span becomes a trailing soft-clip.
        LiftedAlignment trailing = mLifter.liftAlignmentToGenomicCoords(TX_CONTIG, 231, "50M", 0, true);
        assertEquals(new LiftedAlignment(CHR_1, 530, "20M30S", 0, true, true, FORWARD), trailing);

        LiftedAlignment deletionAtLeadingEdge = mLifter.liftAlignmentToGenomicCoords(TX_CONTIG, -2, "3M1D60M", 0, true);
        assertEquals(new LiftedAlignment(CHR_1, 101, "3S60M", 0, true, true, FORWARD), deletionAtLeadingEdge);

        ContigEntry firstTranscript = new ContigEntry(
                new ChrBaseRegion(TX_CONTIG, 1, 100), "G1", "X1", "T1", CHR_1, 1, List.of(new BaseRegion(100, 199)));
        ContigEntry secondTranscript = new ContigEntry(
                new ChrBaseRegion(TX_CONTIG, 601, 700), "G2", "X2", "T2", CHR_1, 1, List.of(new BaseRegion(1000, 1099)));
        LiftedAlignment startsInSpacer = new AlignmentLifter(List.of(firstTranscript, secondTranscript))
                .liftAlignmentToGenomicCoords(TX_CONTIG, 595, "10M", 0, true);
        assertEquals(new LiftedAlignment(CHR_1, 1000, "6S4M", 0, true, true, FORWARD), startsInSpacer);
    }

    @Test
    public void testOverhangThatCannotBeSoftClippedReturnsNull()
    {
        // 6 bases before contigStart with only 4M leading, so the overhang cannot be absorbed into a soft-clip.
        assertNull(mLifter.liftAlignmentToGenomicCoords(TX_CONTIG, -5, "4M10S", 0, true));

        assertNull(mLifter.liftAlignmentToGenomicCoords(TX_CONTIG, 251, "10M", 0, true));
    }

    @Test
    public void testSoftClipLeadingAndTrailingRefBases()
    {
        assertEquals("1S9M", AlignmentLifter.softClipLeadingRefBases(cigarFromStr("10M"), 1).toString());
        assertEquals("9S78M", AlignmentLifter.softClipLeadingRefBases(cigarFromStr("6M1I80M"), 8).toString());
        assertEquals("40M4S", AlignmentLifter.softClipTrailingRefBases(cigarFromStr("40M1D4M"), 5).toString());
    }

    @Test
    public void testSoftClipReturnsNullWhenTooFewRefBases()
    {
        assertNull(AlignmentLifter.softClipLeadingRefBases(cigarFromStr("4M10S"), 6));
    }

    @Test
    public void testSoftClipAlsoClipsIndelLeftAtNewEdge()
    {
        assertEquals("3S80M", AlignmentLifter.softClipLeadingRefBases(cigarFromStr("3M1D80M"), 3).toString());
        assertEquals("5S80M", AlignmentLifter.softClipLeadingRefBases(cigarFromStr("3M2I80M"), 3).toString());
        assertEquals("80M3S", AlignmentLifter.softClipTrailingRefBases(cigarFromStr("80M1D3M"), 3).toString());
        assertEquals("80M5S", AlignmentLifter.softClipTrailingRefBases(cigarFromStr("80M2I3M"), 3).toString());
    }

    @Test
    public void testXaAlignmentsAreLifted()
    {
        List<LiftedAlignment> alignments = mLifter.liftXaAlignments(
                TX_CONTIG + ",+51,50M,1;" + TX_CONTIG + ",+51,50M,1;" + TX_CONTIG + ",-201,30M,2;"
                        + CHR_2 + ",+5000,50M,0;" + TX_CONTIG + ",+251,10M,0;");

        LiftedAlignment forward = new LiftedAlignment(CHR_1, 150, "50M", 1, true, true, FORWARD);
        LiftedAlignment reverse = new LiftedAlignment(CHR_1, 500, "30M", 2, true, false, FORWARD);
        LiftedAlignment genomic = new LiftedAlignment(CHR_2, 5000, "50M", 0, false, true, null);
        assertEquals(List.of(forward, forward, reverse, genomic), alignments);
    }

    @Test
    public void testMalformedXaEntryIsRejected()
    {
        assertThrows(IllegalStateException.class, () -> mLifter.liftXaAlignments(""));
        assertThrows(IllegalStateException.class, () -> mLifter.liftXaAlignments(TX_CONTIG + ",+51,50M;"));
    }

    @Test
    public void testRecordWithoutNmTagIsRejected()
    {
        SAMRecord record = createSamRecordUnpaired("READ_01", CHR_1, 1000, "A".repeat(50), "50M", false, false, null);
        record.setAttribute(NUM_MUTATONS_ATTRIBUTE, null);

        assertThrows(IllegalStateException.class, () -> mLifter.liftRecordToGenomicCoords(record));
    }

    private static ContigEntry threeExonContig()
    {
        return new ContigEntry(
                new ChrBaseRegion(TX_CONTIG, 1, 250), "G", "X", "T", CHR_1, 1,
                List.of(new BaseRegion(100, 199), new BaseRegion(300, 399), new BaseRegion(500, 549)));
    }
}
