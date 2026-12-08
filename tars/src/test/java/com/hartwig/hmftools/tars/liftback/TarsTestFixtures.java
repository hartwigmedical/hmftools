package com.hartwig.hmftools.tars.liftback;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.ALIGNMENT_SCORE_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NUM_MUTATONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.XS_ATTRIBUTE;
import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.tars.common.TarsConstants.MAX_IMPLIED_INTRON_LENGTH;
import static com.hartwig.hmftools.tars.common.TarsConstants.MIN_IMPLIED_INTRON_LENGTH;

import static org.junit.Assert.assertEquals;

import java.io.File;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeInterface;
import com.hartwig.hmftools.common.region.BaseRegion;
import com.hartwig.hmftools.common.region.ChrBaseRegion;
import com.hartwig.hmftools.common.test.MockRefGenome;
import com.hartwig.hmftools.tars.common.ContigEntry;
import com.hartwig.hmftools.tars.liftback.merge.SpliceJunctions;
import com.hartwig.hmftools.tars.liftback.merge.SupplementaryMerger;
import com.hartwig.hmftools.tars.liftback.overhang.OverhangGate;
import com.hartwig.hmftools.tars.liftback.select.AlignmentSelector;

import htsjdk.samtools.Cigar;
import htsjdk.samtools.CigarElement;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;

// Shared fixtures for the liftback suite: the three-exon transcript contig, SAMRecord builders and an in-memory reference genome.
public final class TarsTestFixtures
{
    public static final String GENOMIC_CHR = CHR_1;
    public static final String GENE_ID = "ENSG_TEST";
    public static final String GENE_NAME = "TESTG";
    public static final String TRANS_NAME = "ENST_TEST";
    public static final String TX_CONTIG = "ens" + GENE_ID + "_" + GENE_NAME + "_" + TRANS_NAME;
    public static final MockRefGenome EMPTY_REF_GENOME = new MockRefGenome(true);

    private TarsTestFixtures() { }

    public static SupplementaryMerger supplementaryMerger(
            final EnsemblAnnotationIndex annotationIndex, final RefGenomeInterface refGenome)
    {
        return new SupplementaryMerger(annotationIndex, refGenome, MIN_IMPLIED_INTRON_LENGTH, MAX_IMPLIED_INTRON_LENGTH);
    }

    public static SAMFileHeader nameGroupedHeader(final SAMSequenceRecord... sequences)
    {
        SAMFileHeader header = new SAMFileHeader();
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        for(SAMSequenceRecord sequence : sequences)
        {
            header.addSequence(sequence);
        }
        return header;
    }

    public static void writeBam(final File bam, final SAMFileHeader header, final List<SAMRecord> records)
    {
        try(SAMFileWriter writer = new SAMFileWriterFactory().makeBAMWriter(header, true, bam))
        {
            for(SAMRecord record : records)
            {
                SAMRecord copy = record.deepCopy();
                copy.setHeader(header);
                writer.addAlignment(copy);
            }
        }
    }

    // exon spans on chr1: 100-199, 300-399, 500-549; introns 200-299, 400-499; contig length 250.
    public static ContigEntry threeExonContig()
    {
        return new ContigEntry(
                new ChrBaseRegion(TX_CONTIG, 1, 250), GENE_ID, GENE_NAME, TRANS_NAME, GENOMIC_CHR, 1,
                List.of(new BaseRegion(100, 199), new BaseRegion(300, 399), new BaseRegion(500, 549)));
    }

    public static EnsemblAnnotationIndex junctionIndex(final Set<ChrBaseRegion> junctions)
    {
        Map<ChrBaseRegion, Integer> unknownStrands = new HashMap<>();
        for(ChrBaseRegion junction : junctions)
        {
            unknownStrands.put(junction, 0);
        }
        return new EnsemblAnnotationIndex(new HashMap<>(), unknownStrands);
    }

    public static SAMRecord primaryRecord(final String contig, final int pos, final String cigar)
    {
        return primaryRecord("readX", contig, pos, cigar);
    }

    public static SAMRecord primaryRecord(final String readName, final String contig, final int pos, final String cigar)
    {
        SAMRecord record = mappedRecord(readName, contig, pos, cigar);
        record.setReadPairedFlag(true);
        record.setFirstOfPairFlag(true);
        record.setProperPairFlag(true);
        return record;
    }

    // Mapped record with no pairing flags set - the single-end (Ultima) shape, and the base every other builder layers on.
    public static SAMRecord mappedRecord(final String readName, final String contig, final int pos, final String cigar)
    {
        SAMRecord record = new SAMRecord(new SAMFileHeader());
        record.setReadName(readName);
        record.setReferenceName(contig);
        record.setAlignmentStart(pos);
        record.setCigarString(cigar);
        record.setReadBases(bases("A".repeat(record.getCigar().getReadLength())));
        record.setMappingQuality(60);

        int alignedBases = 0;
        for(CigarElement element : record.getCigar().getCigarElements())
        {
            if(element.getOperator().isAlignment())
            {
                alignedBases += element.getLength();
            }
        }
        record.setAttribute(NUM_MUTATONS_ATTRIBUTE, 0);
        record.setAttribute(ALIGNMENT_SCORE_ATTRIBUTE, alignedBases);
        record.setAttribute(XS_ATTRIBUTE, 0);
        return record;
    }

    // Mapped record on either side of a pair with an explicit strand - for mate-field patching.
    public static SAMRecord pairedRecord(
            final String readName, final boolean firstOfPair, final String contig, final int pos, final String cigar,
            final boolean negativeStrand)
    {
        SAMRecord record = mappedRecord(readName, contig, pos, cigar);
        record.setReadPairedFlag(true);
        record.setFirstOfPairFlag(firstOfPair);
        record.setSecondOfPairFlag(!firstOfPair);
        record.setReadNegativeStrandFlag(negativeStrand);
        return record;
    }

    public static SAMRecord unmappedRecord(final String readName)
    {
        SAMRecord record = new SAMRecord(new SAMFileHeader());
        record.setReadName(readName);
        record.setReadUnmappedFlag(true);
        return record;
    }

    public static SAMRecord pairedUnmappedRecord(final String readName, final boolean firstOfPair)
    {
        SAMRecord record = unmappedRecord(readName);
        record.setReadPairedFlag(true);
        record.setFirstOfPairFlag(firstOfPair);
        record.setSecondOfPairFlag(!firstOfPair);
        return record;
    }

    public static SAMRecord secondMateRecord(final String contig, final int pos, final String cigar)
    {
        return secondMateRecord("readX", contig, pos, cigar);
    }

    public static SAMRecord secondMateRecord(final String readName, final String contig, final int pos, final String cigar)
    {
        SAMRecord record = primaryRecord(readName, contig, pos, cigar);
        record.setFirstOfPairFlag(false);
        record.setSecondOfPairFlag(true);
        return record;
    }

    public static SAMRecord supplementaryRecord(final String contig, final int pos, final String cigar, final String saTag)
    {
        SAMRecord record = supplementaryRecord("readX", contig, pos, cigar);
        record.setAttribute("SA", saTag);
        return record;
    }

    public static SAMRecord supplementaryRecord(final String readName, final String contig, final int pos, final String cigar)
    {
        SAMRecord record = primaryRecord(readName, contig, pos, cigar);
        record.setSupplementaryAlignmentFlag(true);
        return record;
    }

    public static SAMRecord unpairedRecord(final String readName)
    {
        SAMRecord record = new SAMRecord(new SAMFileHeader());
        record.setReadName(readName);
        record.setReadPairedFlag(false);
        return record;
    }

    // Mapped single-end (Ultima) primary: like primaryRecord but with no pairing flags set at all.
    public static SAMRecord unpairedPrimaryRecord(final String contig, final int pos, final String cigar)
    {
        return unpairedPrimaryRecord("readX", contig, pos, cigar);
    }

    public static SAMRecord unpairedPrimaryRecord(final String readName, final String contig, final int pos, final String cigar)
    {
        SAMRecord record = mappedRecord(readName, contig, pos, cigar);
        record.setReadPairedFlag(false);
        return record;
    }

    public static SAMRecord unpairedSupplementaryRecord(final String contig, final int pos, final String cigar, final String saTag)
    {
        SAMRecord record = unpairedPrimaryRecord(contig, pos, cigar);
        record.setSupplementaryAlignmentFlag(true);
        record.setAttribute("SA", saTag);
        return record;
    }

    // Reference genome over a single in-memory chromosome.
    public static RefGenomeInterface refGenome(final String chromosome, final String bases)
    {
        return new TestGenome().with(chromosome, bases(bases)).asRefGenome();
    }

    public static byte[] repeatedBase(final int length, final char base)
    {
        byte[] out = new byte[length];
        Arrays.fill(out, (byte) base);
        return out;
    }

    public static byte[] bases(final String sequence)
    {
        return sequence.getBytes(StandardCharsets.US_ASCII);
    }

    // Mutable in-memory genome for the ref-dependent passes; set() coordinates are 1-based.
    public static final class TestGenome
    {
        private final Map<String, byte[]> mBases = new HashMap<>();

        public TestGenome with(final String chromosome, final int length, final char fill)
        {
            mBases.put(chromosome, repeatedBase(length, fill));
            return this;
        }

        public TestGenome with(final String chromosome, final byte[] bases)
        {
            mBases.put(chromosome, bases);
            return this;
        }

        // Overwrite bases to match a read for NM=0, or to seed a splice motif.
        public TestGenome set(final String chromosome, final int oneBasedStart, final String sequence)
        {
            byte[] seq = mBases.get(chromosome);
            for(int i = 0; i < sequence.length(); ++i)
            {
                seq[oneBasedStart - 1 + i] = (byte) sequence.charAt(i);
            }
            return this;
        }

        // Overwrite a run of one base, e.g. a divergent exon/intron stretch.
        public TestGenome set(final String chromosome, final int oneBasedStart, final int count, final char base)
        {
            byte[] seq = mBases.get(chromosome);
            for(int i = 0; i < count; ++i)
            {
                seq[oneBasedStart - 1 + i] = (byte) base;
            }
            return this;
        }

        public RefGenomeInterface asRefGenome()
        {
            MockRefGenome refGenome = new MockRefGenome(true);
            refGenome.ChromosomeLengths.clear();
            for(Map.Entry<String, byte[]> entry : mBases.entrySet())
            {
                refGenome.RefGenomeMap.put(entry.getKey(), new String(entry.getValue(), StandardCharsets.US_ASCII));
                refGenome.ChromosomeLengths.put(entry.getKey(), entry.getValue().length);
            }
            return refGenome;
        }
    }

    public static void assertValidCigar(final SAMRecord record)
    {
        if(record.getReadUnmappedFlag())
            return;

        Cigar cigar = record.getCigar();
        assertEquals(record.getReadName() + " cigar not normalized", CigarUtils.dropZeroLengthAndMergeSameOps(cigar), cigar);
        assertEquals(record.getReadName() + " cigar read length", record.getReadLength(), cigar.getReadLength());
    }

    public static OverhangGate overhangGate(final RefGenomeInterface refGenome)
    {
        return new OverhangGate(refGenome, new SpliceJunctions(EnsemblAnnotationIndex.fromContigEntries(List.of()), refGenome));
    }

    public static AlignmentSelector alignmentSelector(final EnsemblAnnotationIndex annotationIndex, final RefGenomeInterface refGenome)
    {
        return new AlignmentSelector(annotationIndex, new GenomicAlignmentScorer(refGenome));
    }
}
