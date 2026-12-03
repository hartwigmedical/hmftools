package com.hartwig.hmftools.linx.drivers;

import static com.hartwig.hmftools.common.driver.DriverType.AMP;
import static com.hartwig.hmftools.common.driver.DriverType.DEL;
import static com.hartwig.hmftools.common.driver.DriverType.DRIVERS_PURPLE_SOMATIC;
import static com.hartwig.hmftools.common.driver.DriverType.PARTIAL_AMP;
import static com.hartwig.hmftools.common.driver.LikelihoodMethod.DISRUPTION;
import static com.hartwig.hmftools.linx.LinxConfig.LNX_LOGGER;
import static com.hartwig.hmftools.linx.cn.CnDataLoader.isMaleSample;
import static com.hartwig.hmftools.linx.drivers.GeneCopyNumberRegion.calcGeneCopyNumberRegion;

import java.io.IOException;
import java.util.EnumSet;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.driver.DriverCatalog;
import com.hartwig.hmftools.common.driver.DriverCatalogFile;
import com.hartwig.hmftools.common.driver.DriverType;
import com.hartwig.hmftools.common.driver.ImmutableDriverCatalog;
import com.hartwig.hmftools.common.driver.panel.DriverGene;
import com.hartwig.hmftools.common.ensemblcache.EnsemblDataCache;
import com.hartwig.hmftools.common.gene.GeneData;
import com.hartwig.hmftools.common.gene.TranscriptData;
import com.hartwig.hmftools.common.purple.ReportedStatus;
import com.hartwig.hmftools.linx.gene.BreakendGeneData;
import com.hartwig.hmftools.common.purple.GeneCopyNumber;
import com.hartwig.hmftools.common.purple.GeneCopyNumberFile;
import com.hartwig.hmftools.common.purple.PurityContext;
import com.hartwig.hmftools.common.purple.PurityContextFile;
import com.hartwig.hmftools.linx.cn.CnDataLoader;

public class DriverDataCache
{
    public final EnsemblDataCache GeneTransCache;
    public final CnDataLoader CopyNumberData;
    private final Map<String,DriverGene> mDriverGenes;

    private final List<DriverCatalog> mDriverCatalog;
    private final List<DriverGeneData> mDriverGeneDataList;

    private final List<GeneCopyNumber> mGeneCopyNumberData;

    private String mSampleId;
    private double mSamplePloidy;
    private boolean mIsMale;

    public DriverDataCache(
            final CnDataLoader cnDataLoader, final EnsemblDataCache mGeneTransCache, final Map<String,DriverGene> driverGenes)
    {
        CopyNumberData = cnDataLoader;
        GeneTransCache = mGeneTransCache;
        mDriverGenes = driverGenes;

        mDriverCatalog = Lists.newArrayList();
        mDriverGeneDataList = Lists.newArrayList();
        mGeneCopyNumberData = Lists.newArrayList();

        mSampleId = "";
        mSamplePloidy = 0;
        mIsMale = false;
    }

    public List<DriverCatalog> getDriverCatalog() { return mDriverCatalog; }
    public List<DriverGeneData> getDriverGeneDataList() { return mDriverGeneDataList; }
    public List<GeneCopyNumber> getGeneCopyNumberData() { return mGeneCopyNumberData; }

    public String sampleId() { return mSampleId; }
    public double samplePloidy() { return mSamplePloidy; }
    public boolean isMale() { return mIsMale; }

    public void setSampleId(final String sampleId) { mSampleId = sampleId; }

    public void clearCache()
    {
        mDriverCatalog.clear();
        mDriverGeneDataList.clear();
        mGeneCopyNumberData.clear();
    }

    public static final EnumSet<DriverType> PURPLE_DRIVER_SUBSET = EnumSet.of(AMP, PARTIAL_AMP, DEL);

    public void loadDataFromFile(final String purpleDataPath)
    {
        clearCache();

        try
        {
            PurityContext purityContext = PurityContextFile.read(purpleDataPath, mSampleId);
            setSamplePurityData(purityContext.bestFit().ploidy(), isMaleSample(purityContext));

            mDriverCatalog.addAll(
                    DriverCatalogFile.read(DriverCatalogFile.generateSomaticFilename(purpleDataPath, mSampleId)).stream()
                            .filter(x -> PURPLE_DRIVER_SUBSET.contains(x.driver()))
                            .filter(x -> x.reportedStatus() == ReportedStatus.REPORTED)
                            .collect(Collectors.toList()));

            mGeneCopyNumberData.addAll(
                    GeneCopyNumberFile.read(GeneCopyNumberFile.generateFilename(purpleDataPath, mSampleId)));
        }
        catch(IOException e)
        {
            LNX_LOGGER.error("failed to load driver catalog or purity context: {}", e.toString());
        }
    }

    public void setSamplePurityData(double ploidy, boolean isMale)
    {
        mSamplePloidy = ploidy;
        mIsMale = isMale;
    }

    public DriverGeneData createHomDisruptionDriver(final BreakendGeneData gene, final TranscriptData transData, final DriverType driverType)
    {
        GeneCopyNumber gcnData = findGeneCopyNumber(gene.geneName());

        DriverGene driverGene = mDriverGenes.get(gene.geneName());

        if(driverGene == null)
            return null;

        ReportedStatus reportedStatus = driverGene.reportDisruption() ? ReportedStatus.REPORTED : ReportedStatus.NOT_REPORTED;

        DriverCatalog driverRecord = ImmutableDriverCatalog.builder()
                .driver(driverType)
                .category(driverGene.likelihoodType())
                .gene(gene.geneName())
                .transcript(transData.TransName)
                .isCanonical(transData.IsCanonical)
                .chromosome(gene.chromosome())
                .chromosomeBand(gene.GeneData.KaryotypeBand)
                .likelihoodMethod(DISRUPTION)
                .reportedStatus(reportedStatus)
                .driverLikelihood(1.0)
                .missense(0)
                .nonsense(0)
                .splice(0)
                .inframe(0)
                .frameshift(0)
                .biallelic(true)
                .minCopyNumber(gcnData != null ? gcnData.minCopyNumber() : 0)
                .maxCopyNumber(gcnData != null ? gcnData.maxCopyNumber() : 0)
                .build();

        mDriverCatalog.add(driverRecord);

        GeneData geneData = GeneTransCache.getGeneDataByName(gene.geneName());

        if(geneData == null)
        {
            LNX_LOGGER.warn("gene({}) no Ensembl gene data found", gene.geneName());
            return null;
        }

        GeneCopyNumberRegion copyNumberRegion;

        if(gcnData != null)
            copyNumberRegion = new GeneCopyNumberRegion(gcnData);
        else
            copyNumberRegion = calcGeneCopyNumberRegion(transData, CopyNumberData.getChrCnDataMap().get(geneData.Chromosome));

        DriverGeneData dgData = new DriverGeneData(driverRecord, geneData, transData, copyNumberRegion);
        mDriverGeneDataList.add(dgData);

        return dgData;
    }

    public GeneCopyNumber findGeneCopyNumber(final String geneName)
    {
        for(GeneCopyNumber geneCN : mGeneCopyNumberData)
        {
            if(geneCN.geneName().equals(geneName))
                return geneCN;
        }

        return null;
    }

}
