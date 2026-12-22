package com.hartwig.hmftools.redux.methyl;

import static java.lang.Math.max;
import static java.lang.String.format;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.INVALID_READ_INDEX;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.METHYLATION_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NUM_MUTATONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_A_BYTE;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_C_BYTE;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_G_BYTE;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_T_BYTE;
import static com.hartwig.hmftools.common.redux.BaseQualAdjustment.minQual;
import static com.hartwig.hmftools.common.region.BaseRegion.positionsWithin;
import static com.hartwig.hmftools.common.utils.file.FileDelimiters.ITEM_DELIM;
import static com.hartwig.hmftools.redux.ReduxConfig.RD_LOGGER;
import static com.hartwig.hmftools.redux.methyl.CpGSite.fragmentOrientation;
import static com.hartwig.hmftools.redux.methyl.MethylConstants.METHYL_BASE_QUAL_THRESHOLD;
import static com.hartwig.hmftools.redux.methyl.MethylConstants.METHYL_MAX_ALT_RATE;
import static com.hartwig.hmftools.redux.methyl.MethylConstants.METHYL_MIN_DEPTH;
import static com.hartwig.hmftools.redux.methyl.MethylConstants.METHYL_MIN_METHYLATED_COUNT;
import static com.hartwig.hmftools.redux.methyl.MethylConstants.METHYL_UNCERTAIN;

import java.util.List;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.bam.CigarUtils;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeInterface;
import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.redux.BaseQualAdjustment;
import com.hartwig.hmftools.common.region.ChrBaseRegion;

import htsjdk.samtools.SAMRecord;

public class MethylUtils
{
    public static List<CpGSite> findSites(final ChrBaseRegion region, final RefGenomeInterface refGenome)
    {
        List<CpGSite> sites = Lists.newArrayList();

        int regionStart = region.start();
        int regionEnd = region.end();

        if(regionStart == regionEnd) // to capture this site
            ++regionEnd;

        byte[] refBases = refGenome.getBases(region.Chromosome, regionStart, regionEnd);

        if(refBases == null)
        {
            RD_LOGGER.error("failed to read region({})", region);
            return null;
        }

        for(int i = 0; i < refBases.length - 1; ++i)
        {
            byte base = refBases[i];
            byte nextBase = refBases[i + 1];

            if(base == DNA_C_BYTE && nextBase == DNA_G_BYTE)
            {
                int refPosition = region.start() + i;
                CpGSite site = new CpGSite(region.Chromosome, refPosition);
                sites.add(site);
                ++i;
            }
        }

        return sites;
    }

    public static boolean readCoversSite(final SAMRecord read, final CpGSite site)
    {
        // both bases of the site need to be covered
        return positionsWithin(site.position(), site.endPosition(), read.getAlignmentStart(), read.getAlignmentEnd());
    }

    public static double calcMethylationLikelihood(final CpGSite site)
    {
        boolean cMethylated = aboveMethylatedSide(site.mutationCtoT(), METHYL_MIN_METHYLATED_COUNT, METHYL_BASE_QUAL_THRESHOLD);
        boolean gMethylated = aboveMethylatedSide(site.mutationGtoA(), METHYL_MIN_METHYLATED_COUNT, METHYL_BASE_QUAL_THRESHOLD);

        if(!cMethylated || !gMethylated)
            return 0;

        double depth = site.totalForwardCount() + site.totalReverseCount();

        boolean depthUncertain = site.totalForwardCount() < METHYL_MIN_DEPTH / 2 || site.totalReverseCount() < METHYL_MIN_DEPTH / 2
                || depth < METHYL_MIN_DEPTH;

        double methylationRate = (site.mutationCtoT().Count + site.mutationGtoA().Count) / depth;

        if(depthUncertain)
            return METHYL_UNCERTAIN;

        // check for a high rate of methylation vs any positive alt rate

        // TODO: could consider mutations which match methylation
        int altCount = site.otherMutations().stream().mapToInt(x -> x.Count).sum();
        double altRate = altCount / depth;

        if(altRate >= METHYL_MAX_ALT_RATE)
            return METHYL_UNCERTAIN;

        return methylationRate;
    }

    private static boolean aboveMethylatedSide(final MutationData mutationData, int minCount, double minBaseQual)
    {
        return mutationData.Count >= minCount && mutationData.averageBaseQual() >= minBaseQual;
    }

    protected static void setReadMethylationData(final SAMRecord read, final CpGSite site, double methylationRate)
    {
        if(methylationRate == 0)
            return;

        int readIndex = CigarUtils.getReadIndexFromPosition(read.getAlignmentStart(), read.getCigar().getCigarElements(), site.position());

        if(readIndex == INVALID_READ_INDEX || readIndex >= read.getReadBases().length - 1)
            return;

        byte cBase = read.getReadBases()[readIndex];
        byte gBase = read.getReadBases()[readIndex + 1];

        Orientation fragmentOrientation = fragmentOrientation(read);

        int updatedReadBase = -1;

        if(fragmentOrientation == Orientation.FORWARD)
        {
            if(cBase == DNA_T_BYTE && gBase == DNA_G_BYTE)
            {
                if(methylationRate > 0)
                    updatedReadBase = readIndex;
            }
            else if(methylationRate == METHYL_UNCERTAIN)
            {
                updatedReadBase = readIndex;
            }
        }
        else
        {
            if(cBase == DNA_C_BYTE && gBase == DNA_A_BYTE)
            {
                if(methylationRate > 0)
                    updatedReadBase = readIndex + 1;
            }
            else if(methylationRate == METHYL_UNCERTAIN)
            {
                updatedReadBase = readIndex + 1;
            }
        }

        if(updatedReadBase >= 0)
        {
            if(methylationRate > 0)
            {
                byte refBase = updatedReadBase == readIndex ? DNA_C_BYTE : DNA_G_BYTE;
                byte[] readBases = read.getReadBases();
                readBases[updatedReadBase] = refBase;
                read.setReadBases(readBases);

                // correct NM tag
                Object nm = read.getAttribute(NUM_MUTATONS_ATTRIBUTE);

                if(nm != null && nm instanceof Integer)
                {
                    int newCount = max((int)nm - 1, 0);
                    read.setAttribute(NUM_MUTATONS_ATTRIBUTE, newCount);
                }
            }
            else if(methylationRate == METHYL_UNCERTAIN)
            {
                byte baseQual = read.getBaseQualities()[updatedReadBase];
                byte[] baseQuals = read.getBaseQualities();
                baseQuals[updatedReadBase] = minQual(baseQual, BaseQualAdjustment.BASE_QUAL_MINIMUM);
                read.setBaseQualities(baseQuals);
            }
        }

        setMethylationTag(read, readIndex, methylationRate);
    }

    protected static void setMethylationTag(final SAMRecord read, int readIndex, double likelhood)
    {
        String methylData = format("%d=%.2f", readIndex, likelhood);
        String methylTag = read.getStringAttribute(METHYLATION_ATTRIBUTE);

        if(methylTag == null)
        {
            read.setAttribute(METHYLATION_ATTRIBUTE, methylData);
        }
        else
        {
            read.setAttribute(METHYLATION_ATTRIBUTE, methylTag + ITEM_DELIM + methylData);
        }
    }
}
