package com.hartwig.hmftools.redux.methyl;

import static java.lang.String.format;
import static java.lang.String.valueOf;

import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_C_BYTE;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_G_BYTE;
import static com.hartwig.hmftools.common.utils.file.FileDelimiters.ITEM_DELIM;
import static com.hartwig.hmftools.common.utils.file.FileDelimiters.TSV_DELIM;
import static com.hartwig.hmftools.redux.ReduxConfig.RD_LOGGER;

import java.io.BufferedWriter;
import java.io.File;
import java.io.IOException;
import java.util.List;
import java.util.StringJoiner;
import java.util.concurrent.Callable;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.bam.BamSlicerFilter;
import com.hartwig.hmftools.common.genome.refgenome.RefGenomeInterface;
import com.hartwig.hmftools.common.region.ChrBaseRegion;

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMRecordIterator;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;

public class SiteBamProcessor implements Callable<Void>
{
    private final RefGenomeInterface mRefGenome;
    private final SamReader mSamReader;
    private ChrBaseRegion mCurrentRegion;
    private final List<CpGSite> mSites;
    private final BamSlicerFilter mRecordFilter;
    private final BufferedWriter mWriter;

    public SiteBamProcessor(
            final RefGenomeInterface refGenome, final String bamFile, final String refGenomeFile, final BufferedWriter writer)
    {
        mRefGenome = refGenome;
        mWriter = writer;

        mSamReader = SamReaderFactory.makeDefault().referenceSequence(new File(refGenomeFile)).open(new File(bamFile));

        mRecordFilter = new BamSlicerFilter(0, false, true, false);

        mCurrentRegion = null;
        mSites = Lists.newArrayList();
    }

    @Override
    public Void call()
    {
        processBam();
        writeSiteResults(mWriter, mSites);
        return null;
    }

    public void initialiseRegion(final ChrBaseRegion region)
    {
        mCurrentRegion = region;

        // find candidate sites
        findSites();
    }

    private static final int SLICE_BUFFER = 151 * 2; // should read from IlluminaBamUtils once Redux v2.1 is sync'ed
    private static final int SITE_COUNT_LOG = 1000;

    public void processBam()
    {
        if(mSites.isEmpty())
            return;

        int nextLog = SITE_COUNT_LOG;

        int index = 0;
        while(index < mSites.size())
        {
            CpGSite firstSite = mSites.get(index);

            int nextIndex = index + 1;

            List<CpGSite> proximateSites = Lists.newArrayList(firstSite);

            while(nextIndex < mSites.size())
            {
                CpGSite nextSite = mSites.get(nextIndex);

                if(nextSite.position() - firstSite.position() <= SLICE_BUFFER)
                {
                    proximateSites.add(nextSite);
                    ++nextIndex;
                }
                else
                {
                    break;
                }
            }

            sliceBamRegion(proximateSites);
            index = nextIndex + 1;

            if(index >= nextLog)
            {
                RD_LOGGER.debug("region({}) processed {}/{} sites", mCurrentRegion, index, mSites.size());
                nextLog += SITE_COUNT_LOG;
            }
        }
    }

    private void sliceBamRegion(final List<CpGSite> sites)
    {
        CpGSite firstSite = sites.get(0);
        CpGSite lastSite = sites.get(sites.size() - 1);

        // add one to the end so the read covers the G base of a each site
        SAMRecordIterator readIterator = mSamReader.queryOverlapping(
                mCurrentRegion.Chromosome, firstSite.position(), lastSite.position() + 1);

        while(readIterator.hasNext())
        {
            SAMRecord read = readIterator.next();

            if(!mRecordFilter.passesFilters(read))
                continue;

            for(CpGSite site : sites)
            {
                site.processRead(read);
            }
        }

        readIterator.close();
    }

    private void findSites()
    {
        mSites.clear();

        byte[] refBases = mRefGenome.getBases(mCurrentRegion.Chromosome, mCurrentRegion.start(), mCurrentRegion.end());

        if(refBases == null)
        {
            RD_LOGGER.error("failed to read region({})", mCurrentRegion);
            return;
        }

        for(int i = 0; i < refBases.length - 1; ++i)
        {
            byte base = refBases[i];
            byte nextBase = refBases[i + 1];

            if(base == DNA_C_BYTE && nextBase == DNA_G_BYTE)
            {
                int refPosition = mCurrentRegion.start() + i;
                CpGSite site = new CpGSite(mCurrentRegion.Chromosome, refPosition);
                mSites.add(site);
                ++i;
            }
        }

        RD_LOGGER.debug("region({}) found {} CpG sites", mCurrentRegion, mSites.size());
    }

    public synchronized static void writeSiteResults(final BufferedWriter writer, final List<CpGSite> sites)
    {
        try
        {
            for(CpGSite site : sites)
            {
                StringJoiner sj = new StringJoiner(TSV_DELIM);
                sj.add(site.chromosome());
                sj.add(valueOf(site.position()));
                sj.add(valueOf(site.totalReads()));
                sj.add(valueOf(site.refCount()));

                sj.add(valueOf(site.mutationCtoT().Count));
                sj.add(valueOf(site.mutationCtoT().averageBaseQual()));
                sj.add(valueOf(site.mutationGtoA().Count));
                sj.add(valueOf(site.mutationGtoA().averageBaseQual()));

                StringJoiner otherMuts = new StringJoiner(ITEM_DELIM);

                for(MutationData mutation : site.otherMutations())
                {
                    otherMuts.add(format("%s%s=%d abq=%d",
                            mutation.Alt,
                            mutation.Orient == null ? "Inv" : (mutation.Orient.isForward() ? "Fwd" : "Rev"),
                            mutation.Count, mutation.averageBaseQual()));
                }

                sj.add(otherMuts.toString());

                writer.write(sj.toString());
                writer.newLine();
            }
        }
        catch(IOException e)
        {
            RD_LOGGER.error("failed to write site data: {}", e.toString());
        }
    }
}
