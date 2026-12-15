package com.hartwig.hmftools.purple.germline;

import static java.lang.Math.max;

import static com.hartwig.hmftools.common.driver.panel.DriverGeneGermlineReporting.ANY;
import static com.hartwig.hmftools.common.driver.panel.DriverGeneGermlineReporting.VARIANT_NOT_LOST;
import static com.hartwig.hmftools.common.driver.panel.DriverGeneGermlineReporting.WILDTYPE_LOST;
import static com.hartwig.hmftools.common.genome.region.Orientation.ORIENT_FWD;
import static com.hartwig.hmftools.common.genome.region.Orientation.ORIENT_REV;
import static com.hartwig.hmftools.common.purple.GermlineStatus.AMPLIFICATION;
import static com.hartwig.hmftools.common.purple.GermlineStatus.HET_DELETION;
import static com.hartwig.hmftools.common.purple.GermlineStatus.HOM_DELETION;
import static com.hartwig.hmftools.common.purple.GermlineStatus.UNKNOWN;
import static com.hartwig.hmftools.common.purple.ReportedStatus.NONE;
import static com.hartwig.hmftools.common.purple.ReportedStatus.NOT_REPORTED;
import static com.hartwig.hmftools.common.purple.ReportedStatus.REPORTED;
import static com.hartwig.hmftools.common.region.BaseRegion.positionWithin;
import static com.hartwig.hmftools.common.region.BaseRegion.positionsOverlap;
import static com.hartwig.hmftools.common.sv.StartEndIterator.SE_END;
import static com.hartwig.hmftools.common.sv.StartEndIterator.SE_START;
import static com.hartwig.hmftools.common.sv.StructuralVariantType.BND;
import static com.hartwig.hmftools.common.sv.StructuralVariantType.DEL;
import static com.hartwig.hmftools.common.sv.StructuralVariantType.DUP;
import static com.hartwig.hmftools.common.sv.StructuralVariantType.INS;
import static com.hartwig.hmftools.common.sv.StructuralVariantType.SGL;
import static com.hartwig.hmftools.common.variant.CommonVcfTags.PASS_FILTER;
import static com.hartwig.hmftools.purple.PurpleConstants.GERMLINE_AMP_DEL_CN_CONSISTENCY_MACN_PERC;
import static com.hartwig.hmftools.purple.PurpleConstants.GERMLINE_AMP_DEL_CN_CONSISTENCY_MIN;
import static com.hartwig.hmftools.purple.PurpleConstants.GERMLINE_AMP_DEL_COHORT_FREQ;
import static com.hartwig.hmftools.purple.PurpleConstants.GERMLINE_AMP_DEL_GENE_BUFFER;
import static com.hartwig.hmftools.purple.PurpleConstants.GERMLINE_AMP_DEL_MIN_DEPTH_WINDOW_COUNT;
import static com.hartwig.hmftools.purple.PurpleConstants.GERMLINE_AMP_DEL_REGION_MATCH_BUFFER;
import static com.hartwig.hmftools.purple.PurpleConstants.GERMLINE_AMP_DEL_SHORT_SV_LENGTH;
import static com.hartwig.hmftools.purple.PurpleConstants.WINDOW_SIZE;
import static com.hartwig.hmftools.purple.PurpleUtils.PPL_LOGGER;
import static com.hartwig.hmftools.purple.drivers.DeletionDrivers.MAX_COPY_NUMBER_DEL;
import static com.hartwig.hmftools.purple.region.GermlineStatusCalcs.GERMLINE_LIKELY_DIPLOID_UPPER_THRESHOLD;

import java.util.List;
import java.util.Map;

import com.google.common.collect.Lists;
import com.google.common.collect.Maps;
import com.hartwig.hmftools.common.driver.DriverCatalog;
import com.hartwig.hmftools.common.driver.DriverType;
import com.hartwig.hmftools.common.driver.ImmutableDriverCatalog;
import com.hartwig.hmftools.common.driver.LikelihoodMethod;
import com.hartwig.hmftools.common.driver.panel.DriverGene;
import com.hartwig.hmftools.common.ensemblcache.EnsemblDataCache;
import com.hartwig.hmftools.common.gene.ExonData;
import com.hartwig.hmftools.common.gene.GeneData;
import com.hartwig.hmftools.common.gene.TranscriptData;
import com.hartwig.hmftools.common.purple.GermlineAmpDel;
import com.hartwig.hmftools.common.purple.GermlineDetectionMethod;
import com.hartwig.hmftools.common.purple.GermlineStatus;
import com.hartwig.hmftools.common.purple.PurpleCopyNumber;
import com.hartwig.hmftools.common.purple.ReportedStatus;
import com.hartwig.hmftools.common.sv.StructuralVariant;
import com.hartwig.hmftools.common.sv.StructuralVariantLeg;
import com.hartwig.hmftools.common.sv.StructuralVariantType;
import com.hartwig.hmftools.purple.drivers.AmpDelRegionFrequency;
import com.hartwig.hmftools.purple.region.ObservedRegion;

import org.jetbrains.annotations.Nullable;

public class GermlineAmpDelFinder
{
    private static final double HOM_DELETION_CUTOFF = 0.5;

    public interface GeneDataSupplier
    {
        List<GeneData> getGeneData(String chromosome);

        TranscriptData getTranscriptData(String geneId);
    }

    private record EnsemblDataSupplier(EnsemblDataCache mCache) implements GeneDataSupplier
    {
        @Override
        public List<GeneData> getGeneData(final String chromosome)
        {
            return mCache.getChrGeneDataMap().getOrDefault(chromosome, List.of());
        }

        @Override
        public TranscriptData getTranscriptData(final String geneId)
        {
            return mCache.getTranscriptData(geneId, "");
        }
    }

    private final Map<String, DriverGene> mDriverGenes;
    private final GeneDataSupplier mGeneDataCache;
    private final GermlineAmpDelFrequencyCache mCohortFrequency;

    private final List<GermlineAmpDel> mEvents;
    private final List<DriverCatalog> mDrivers;

    public GermlineAmpDelFinder(
            final Map<String, DriverGene> driverGenes, final EnsemblDataCache geneDataCache,
            final GermlineAmpDelFrequencyCache cohortFrequency)
    {
        this(driverGenes, new EnsemblDataSupplier(geneDataCache), cohortFrequency);
    }

    public GermlineAmpDelFinder(
            final Map<String, DriverGene> driverGenes, final GeneDataSupplier geneDataCache,
            final GermlineAmpDelFrequencyCache cohortFrequency)
    {
        mGeneDataCache = geneDataCache;
        mDriverGenes = driverGenes;
        mCohortFrequency = cohortFrequency;

        mEvents = Lists.newArrayList();
        mDrivers = Lists.newArrayList();
    }

    public List<GermlineAmpDel> getEvents()
    {
        return mEvents;
    }

    public List<DriverCatalog> getDrivers()
    {
        return mDrivers;
    }

    public void findEvents(
            final List<PurpleCopyNumber> copyNumbers, final List<ObservedRegion> fittedRegions, final List<StructuralVariant> germlineSVs)
    {
        CopyNumberSearchState copyNumberSearchState = new CopyNumberSearchState();

        Map<String,List<StructuralVariant>> germlineSvMap = buildGermlineSvMap(germlineSVs);

        for(int i = 0; i < fittedRegions.size(); ++i)
        {
            ObservedRegion region = fittedRegions.get(i);

            GermlineStatus germlineStatus = region.germlineStatus();

            if(germlineStatus != HOM_DELETION && germlineStatus != HET_DELETION && germlineStatus != AMPLIFICATION)
            {
                continue;
            }

            PurpleCopyNumber matchedCopyNumber = findMatchingCopyNumber(region, copyNumbers, copyNumberSearchState);

            ObservedRegion nextRegion = i < fittedRegions.size() - 1 ? fittedRegions.get(i + 1) : null;
            if(nextRegion != null && !nextRegion.chromosome().equals(region.chromosome()))
            {
                nextRegion = null;
            }

            MatchedStructuralVariant[] matchingSVs = findMatchingGermlineSVs(region, nextRegion, germlineSvMap, germlineStatus);

            findOverlappingDriverGene(region, nextRegion, matchedCopyNumber, matchingSVs, germlineStatus);
        }
    }

    private static class MatchedStructuralVariant
    {
        public final StructuralVariant Variant;
        public final boolean IsStart;

        public MatchedStructuralVariant(final StructuralVariant variant, final boolean isStart)
        {
            Variant = variant;
            IsStart = isStart;
        }

        public int position()
        {
            return Variant.position(IsStart);
        }
    }

    private Map<String,List<StructuralVariant>> buildGermlineSvMap(final List<StructuralVariant> germlineSVs)
    {
        Map<String,List<StructuralVariant>> germlineSvMap = Maps.newHashMap();

        for(StructuralVariant variant : germlineSVs)
        {
            String chromosomeStart = variant.chromosome(true);
            List<StructuralVariant> svs = germlineSvMap.get(chromosomeStart);

            if(svs == null)
            {
                svs = Lists.newArrayList();
                germlineSvMap.put(chromosomeStart, svs);
            }

            svs.add(variant);

            if(variant.type() == BND)
            {
                String chromosomeEnd = variant.chromosome(false);
                svs = germlineSvMap.get(chromosomeEnd);

                if(svs == null)
                {
                    svs = Lists.newArrayList();
                    germlineSvMap.put(chromosomeEnd, svs);
                }

                svs.add(variant);
            }
        }

        return germlineSvMap;
    }

    MatchedStructuralVariant[] findMatchingGermlineSVs(
            final ObservedRegion region, @Nullable final ObservedRegion nextRegion,
            final Map<String,List<StructuralVariant>> germlineSvMap, final GermlineStatus germlineStatus)
    {
        MatchedStructuralVariant[] matchingSVs = new MatchedStructuralVariant[] { null, null };

        // for longer CN events, don't allow a match with a clear short isolated SV
        boolean requireNonLocalSv = region.end() - region.maxStart() > GERMLINE_AMP_DEL_SHORT_SV_LENGTH;

        for(int se = SE_START; se <= SE_END; ++se)
        {
            int regionStart;
            int regionEnd;
            byte requiredOrientation = (se == SE_START) ? ORIENT_FWD : ORIENT_REV;
            if(germlineStatus == AMPLIFICATION)
            {
                requiredOrientation = (byte) (-1 * requiredOrientation);
            }

            if(se == SE_START)
            {
                regionStart = region.minStart();
                regionEnd = region.maxStart();
            }
            else
            {
                regionEnd = nextRegion != null ? nextRegion.maxStart() - 1 : region.end();
                regionStart = region.end();
            }

            regionStart -= WINDOW_SIZE;
            regionEnd += WINDOW_SIZE;

            // first check if the matched SV for the start also matches at the end
            if(matchingSVs[SE_START] != null && matchingSVs[SE_START].Variant.end() != null)
            {
                StructuralVariant sv = matchingSVs[SE_START].Variant;

                if(legMatchesRegion(sv.end(), region.chromosome(), regionStart, regionEnd, requiredOrientation))
                {
                    matchingSVs[SE_END] = new MatchedStructuralVariant(sv, false);
                    break;
                }
            }

            List<StructuralVariant> germlineSVs = germlineSvMap.get(region.chromosome());

            if(germlineSVs == null)
                continue;

            for(StructuralVariant variant : germlineSVs)
            {
                if(requireNonLocalSv && isShortUnlinkedSv(variant))
                    continue;

                for(int varSe = SE_START; varSe <= SE_END; ++varSe)
                {
                    boolean isStart = varSe == SE_START;
                    StructuralVariantLeg leg = isStart ? variant.start() : variant.end();

                    if(leg == null)
                    {
                        continue;
                    }

                    if(!legMatchesRegion(leg, region.chromosome(), regionStart, regionEnd, requiredOrientation))
                    {
                        continue;
                    }

                    if(matchingSVs[se] == null || selectNewBySvType(variant.type(), matchingSVs[se].Variant.type(), germlineStatus))
                    {
                        matchingSVs[se] = new MatchedStructuralVariant(variant, isStart);
                    }
                }
            }
        }

        return matchingSVs;
    }

    private static boolean legMatchesRegion(
            final StructuralVariantLeg leg, final String regionChr, int regionStart, int regionEnd, byte requiredOrientation)
    {
        return leg.chromosome().equals(regionChr) && positionWithin(leg.position(), regionStart, regionEnd)
                && leg.orientation() == requiredOrientation;
    }

    private static boolean selectNewBySvType(
            final StructuralVariantType newType, final StructuralVariantType existingType, final GermlineStatus germlineStatus)
    {
        StructuralVariantType preferredType = germlineStatus == AMPLIFICATION ? DUP : DEL;
        if(existingType == preferredType)
        {
            return false;
        }

        return newType == preferredType;
    }

    private static boolean isShortUnlinkedSv(final StructuralVariant sv)
    {
        if(sv.type() != DEL && sv.type() != DUP && sv.type() != INS)
            return false;

        int length = sv.position(false) - sv.position(true);

        if(length > GERMLINE_AMP_DEL_SHORT_SV_LENGTH)
            return false;

        return (sv.startLinkedBy() == null || sv.startLinkedBy().isEmpty()) && (sv.endLinkedBy() == null || sv.endLinkedBy().isEmpty());
    }

    private static class CopyNumberSearchState
    {
        public int ChrStartIndex = 0;
        public int ChrEndIndex = 0;
        public String CurrentChromosome = "";

        public CopyNumberSearchState() {}
    }

    private PurpleCopyNumber findMatchingCopyNumber(
            final ObservedRegion region, final List<PurpleCopyNumber> copyNumbers, final CopyNumberSearchState searchState)
    {
        if(copyNumbers.isEmpty())
        {
            return null;
        }

        PurpleCopyNumber matchedCopyNumber = null;

        String chromosome = region.chromosome();
        int regionStart = region.start();
        int regionEnd = region.end();

        // find the overlapping / matching copy number region (skipped for germline-only)
        // both copy numbers and fitted regions are ordered by chromosome and position
        if(!searchState.CurrentChromosome.equals(chromosome))
        {
            for(int index = searchState.ChrStartIndex; index < copyNumbers.size(); ++index)
            {
                PurpleCopyNumber copyNumber = copyNumbers.get(index);

                if(copyNumber.chromosome().equals(chromosome) && !searchState.CurrentChromosome.equals(chromosome))
                {
                    searchState.CurrentChromosome = chromosome;
                    searchState.ChrStartIndex = index;
                }
                else if(searchState.CurrentChromosome.equals(chromosome) && !copyNumber.chromosome().equals(chromosome))
                {
                    searchState.ChrEndIndex = index - 1;
                    break;
                }
            }
        }

        if(searchState.ChrEndIndex < searchState.ChrStartIndex)
        {
            searchState.ChrEndIndex = copyNumbers.size() - 1;
        }

        for(int index = searchState.ChrStartIndex; index <= searchState.ChrEndIndex; ++index)
        {
            PurpleCopyNumber copyNumber = copyNumbers.get(index);

            if(!copyNumber.chromosome().equals(chromosome))
            {
                break;
            }

            if(positionsOverlap(copyNumber.start(), copyNumber.end(), regionStart, regionEnd))
            {
                matchedCopyNumber = copyNumber;
                break;
            }
        }

        return matchedCopyNumber;
    }

    static final String FILTER_CN_INCONSISTENCY = "INCONSISTENT_CN";
    static final String FILTER_COHORT_FREQ = "COHORT_FREQ";
    static final String FILTER_LOW_DEPTH_NO_SVS = "LOW_DEPTH_NO_SVS";

    private List<String> checkFilters(
            final ObservedRegion region, final ObservedRegion nextRegion, final PurpleCopyNumber copyNumber,
            int cohortFrequency, final GermlineStatus germlineStatus)
    {
        final List<String> filters = Lists.newArrayList();

        boolean isSVBounded = regionStartsWithSV(region) || regionStartsWithSV(nextRegion);
        if(!isSVBounded && region.depthWindowCount() < GERMLINE_AMP_DEL_MIN_DEPTH_WINDOW_COUNT)
        {
            filters.add(FILTER_LOW_DEPTH_NO_SVS);
        }

        if(copyNumber != null && germlineStatus != GermlineStatus.AMPLIFICATION)
        {
            double cnInconsistency = region.refNormalisedCopyNumber() - copyNumber.majorAlleleCopyNumber();

            double cnLimit = max(
                    GERMLINE_AMP_DEL_CN_CONSISTENCY_MIN, copyNumber.majorAlleleCopyNumber() * GERMLINE_AMP_DEL_CN_CONSISTENCY_MACN_PERC);

            if(cnInconsistency > cnLimit)
            {
                filters.add(FILTER_CN_INCONSISTENCY);
            }
        }

        if(cohortFrequency >= GERMLINE_AMP_DEL_COHORT_FREQ)
        {
            filters.add(FILTER_COHORT_FREQ);
        }

        return filters;
    }

    private static boolean regionStartsWithSV(ObservedRegion nextRegion)
    {
        return nextRegion != null && nextRegion.support() != null && nextRegion.support().isSV();
    }

    private void findOverlappingDriverGene(
            final ObservedRegion region, final ObservedRegion nextRegion, final PurpleCopyNumber matchedCopyNumber,
            final MatchedStructuralVariant[] matchingSVs, final GermlineStatus germlineStatus)
    {
        // now find genes
        List<GeneData> geneDataList = mGeneDataCache.getGeneData(region.chromosome());

        if(geneDataList == null)
            return;

        final boolean germlineSvAtStart = matchingSVs[SE_START] != null;
        int adjustPosStart = germlineSvAtStart ? matchingSVs[SE_START].position() : region.start();
        final boolean germlineSvAtEnd = matchingSVs[SE_END] != null;
        int adjustPosEnd = germlineSvAtEnd ? matchingSVs[SE_END].position() : region.end();

        int regionLowerPos = germlineSvAtStart ? adjustPosStart : adjustPosStart - GERMLINE_AMP_DEL_GENE_BUFFER;
        int regionHighPos = germlineSvAtEnd ? adjustPosEnd : adjustPosEnd + GERMLINE_AMP_DEL_GENE_BUFFER;

        // set the status in the tumor
        GermlineStatus tumorAmpDelStatus = germlineStatus;
        double tumorCopyNumber = region.refNormalisedCopyNumber();

        if(germlineStatus == HET_DELETION && tumorCopyNumber < HOM_DELETION_CUTOFF)
        {
            tumorAmpDelStatus = HOM_DELETION;
        }
        else if(germlineStatus == AMPLIFICATION)
        {
            if(tumorCopyNumber >= GERMLINE_LIKELY_DIPLOID_UPPER_THRESHOLD)
                tumorAmpDelStatus = AMPLIFICATION;
        }

        // find overlapping driver genes
        List<GeneData> overlappingGenes = Lists.newArrayList();
        List<DriverGene> driverGenes = Lists.newArrayList();
        List<TranscriptData> transcripts = Lists.newArrayList();

        for(GeneData geneData : geneDataList)
        {
            if(regionLowerPos > geneData.GeneEnd)
            {
                continue;
            }

            if(regionHighPos < geneData.GeneStart)
            {
                break;
            }

            if(positionsOverlap(geneData.GeneStart, geneData.GeneEnd, regionLowerPos, regionHighPos))
            {
                overlappingGenes.add(geneData);

                DriverGene driverGene = mDriverGenes.get(geneData.GeneName);

                if(driverGene != null)
                {
                    driverGenes.add(driverGene);
                }
            }
        }

        if(overlappingGenes.isEmpty())
            return;

        AmpDelRegionFrequency.EventType eventType = germlineStatus == AMPLIFICATION ?
                AmpDelRegionFrequency.EventType.AMP : AmpDelRegionFrequency.EventType.DEL;

        int cohortFrequency = mCohortFrequency.getRegionFrequency(
                region.chromosome(), region.start(), region.end(), GERMLINE_AMP_DEL_REGION_MATCH_BUFFER, eventType);

        List<String> filters = checkFilters(region, nextRegion, matchedCopyNumber, cohortFrequency, germlineStatus);

        List<GeneData> deletedGenes = Lists.newArrayList();
        List<int[]> deletedExonRanges = Lists.newArrayList();

        for(GeneData geneData : overlappingGenes)
        {
            TranscriptData transData = mGeneDataCache.getTranscriptData(geneData.GeneId);

            if(transData == null)
            {
                continue;
            }

            List<ExonData> overlappedExons = transData.exons().stream()
                    .filter(x -> positionsOverlap(x.Start, x.End, regionLowerPos, regionHighPos)).toList();

            if(overlappedExons.isEmpty())
            {
                continue;
            }

            PPL_LOGGER.trace("region({}: {}-{}) overlaps gene({}) exons({})",
                    region.chromosome(), region.start(), region.end(), geneData.GeneName, overlappedExons.size());

            int exonRankMin = overlappedExons.stream().mapToInt(x -> x.Rank).min().orElse(0);
            int exonRankMax = overlappedExons.stream().mapToInt(x -> x.Rank).max().orElse(0);

            transcripts.add(transData);
            deletedGenes.add(geneData);
            deletedExonRanges.add(new int[] { exonRankMin, exonRankMax });
        }

        if(transcripts.isEmpty())
        {
            return;
        }

        double germlineCopyNumber = region.observedNormalRatio() * 2;
        String filter = filters.isEmpty() ? PASS_FILTER : String.join(";", filters);
        for(int i = 0; i < deletedGenes.size(); ++i)
        {
            GeneData geneData = deletedGenes.get(i);
            int[] deletedExonRange = deletedExonRanges.get(i);

            ReportedStatus reportedStatus = NONE;

            if(filters.isEmpty())
            {
                for(DriverGene driverGene : driverGenes)
                {
                    if(driverGene.gene().equals(geneData.GeneName))
                    {
                        reportedStatus = reportEvent(driverGene, germlineStatus) ? REPORTED : NOT_REPORTED;
                    }
                }
            }

            TranscriptData transData = transcripts.stream().filter(x -> x.GeneId.equals(geneData.GeneId)).findFirst().orElse(null);
            String transcriptName = transData != null ? transData.TransName : "";

            boolean isPartial = transData != null && (deletedExonRange[0] > 1 || deletedExonRange[1] < transData.exons().size());

            mEvents.add(new GermlineAmpDel(
                    geneData.GeneName, transcriptName, region.chromosome(), geneData.KaryotypeBand, adjustPosStart, adjustPosEnd,
                    region.depthWindowCount(), deletedExonRange[0], deletedExonRange[1], isPartial,
                    GermlineDetectionMethod.SEGMENT, region.germlineStatus(), tumorAmpDelStatus, germlineCopyNumber, tumorCopyNumber,
                    filter, cohortFrequency, reportedStatus));
        }

        if(!filters.isEmpty())
        {
            return;
        }

        for(TranscriptData transData : transcripts)
        {
            GeneData geneData = overlappingGenes.stream().filter(x -> x.GeneId.equals(transData.GeneId)).findFirst().orElse(null);
            DriverGene driverGene = driverGenes.stream().filter(x -> x.gene().equals(geneData.GeneName)).findFirst().orElse(null);

            if(driverGene == null)
            {
                continue;
            }

            // only create one record even if multiple sections of the gene are deleted
            if(mDrivers.stream().anyMatch(x -> x.gene().equals(geneData.GeneName) && x.transcript().equals(transData.TransName)))
            {
                continue;
            }

            ReportedStatus reportedStatus = reportEvent(driverGene, germlineStatus) ? REPORTED : NOT_REPORTED;

            // create a driver record for reportable genes
            DriverCatalog driverCatalog = ImmutableDriverCatalog.builder()
                    .chromosome(region.chromosome())
                    .chromosomeBand(geneData.KaryotypeBand)
                    .gene(geneData.GeneName)
                    .transcript(transData.TransName)
                    .isCanonical(transData.IsCanonical)
                    .driver(DriverType.GERMLINE_DELETION)
                    .category(driverGene.likelihoodType())
                    .driverLikelihood(1)
                    .reportedStatus(reportedStatus)
                    .missense(0)
                    .nonsense(0)
                    .splice(0)
                    .inframe(0)
                    .frameshift(0)
                    .biallelic(region.refNormalisedCopyNumber() < MAX_COPY_NUMBER_DEL)
                    .minCopyNumber(region.refNormalisedCopyNumber())
                    .maxCopyNumber(region.refNormalisedCopyNumber())
                    .likelihoodMethod(LikelihoodMethod.GERMLINE)
                    .build();

            mDrivers.add(driverCatalog);
        }
    }

    private static boolean reportEvent(final DriverGene driverGene, final GermlineStatus germlineStatus)
    {
        if(germlineStatus == AMPLIFICATION)
        {
            return driverGene.reportGermlineAmplification();
        }
        else if(germlineStatus == HET_DELETION || germlineStatus == HOM_DELETION)
        {
            // check requirements on the germline disruption field: WILDTYPE_LOST - requires an LOH for the deletion to be reportable
            if(driverGene.reportGermlineDeletion() == ANY || driverGene.reportGermlineDeletion() == VARIANT_NOT_LOST)
            {
                return true;
            }
            else
            {
                return driverGene.reportGermlineDeletion() == WILDTYPE_LOST && germlineStatus == HOM_DELETION;
            }
        }
        else
        {
            return false;
        }
    }
}
