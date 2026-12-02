package com.hartwig.hmftools.linx.fusion;

import static java.lang.Math.max;

import static com.hartwig.hmftools.common.gene.CodingBaseData.PHASE_NONE;
import static com.hartwig.hmftools.common.fusion.FusionCommon.FS_DOWN;
import static com.hartwig.hmftools.common.fusion.FusionCommon.FS_UP;
import static com.hartwig.hmftools.common.fusion.KnownFusionType.EXON_DEL_DUP;
import static com.hartwig.hmftools.common.fusion.KnownFusionType.ENHANCER_KNOWN_PAIR;
import static com.hartwig.hmftools.common.fusion.KnownFusionType.ENHANCER_PROMISCUOUS;
import static com.hartwig.hmftools.common.fusion.KnownFusionType.KNOWN_PAIR;
import static com.hartwig.hmftools.common.fusion.KnownFusionType.NONE;
import static com.hartwig.hmftools.common.fusion.KnownFusionType.PROMISCUOUS_3;
import static com.hartwig.hmftools.common.fusion.KnownFusionType.PROMISCUOUS_5;

import static com.hartwig.hmftools.common.gene.TranscriptUtils.tickPhaseForward;
import static com.hartwig.hmftools.common.sv.StartEndIterator.SE_END;
import static com.hartwig.hmftools.common.sv.StartEndIterator.SE_START;
import static com.hartwig.hmftools.linx.LinxConfig.LNX_LOGGER;
import static com.hartwig.hmftools.linx.fusion.FusionConfig.LOG_INVALID_REASON;
import static com.hartwig.hmftools.linx.fusion.FusionConfig.processSvGeneDebug;
import static com.hartwig.hmftools.linx.fusion.FusionConstants.REQUIRED_BIOTYPES;
import static com.hartwig.hmftools.linx.fusion.FusionReportability.checkProteinDomains;
import static com.hartwig.hmftools.linx.fusion.FusionReportability.determineReportability;
import static com.hartwig.hmftools.linx.fusion.FusionReportability.findTopPriorityFusion;
import static com.hartwig.hmftools.linx.fusion.FusionReportability.validProteinDomains;
import static com.hartwig.hmftools.common.linx.FusionReportableReason.PROTEIN_DOMAINS;

import java.util.List;
import java.util.Map;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.ensemblcache.EnsemblDataCache;
import com.hartwig.hmftools.common.fusion.KnownFusionData;
import com.hartwig.hmftools.common.linx.FusionReportableReason;
import com.hartwig.hmftools.linx.gene.BreakendGeneData;
import com.hartwig.hmftools.common.fusion.KnownFusionCache;
import com.hartwig.hmftools.linx.gene.BreakendTransData;
import com.hartwig.hmftools.common.gene.TranscriptProteinData;

public class FusionFinder
{
    private final FusionConfig mConfig;
    private final KnownFusionCache mKnownFusionCache;

    private final EnsemblDataCache mGeneTransCache;
    private final FusionIdGenerator mFusionIds;
    private final List<String> mInvalidReasons;
    private SpecialFusions mSpecialFusions;

    public FusionFinder(final FusionConfig config, final EnsemblDataCache geneTransCache, final KnownFusionCache knownFusionCache)
    {
        mConfig = config;
        mGeneTransCache = geneTransCache;
        mKnownFusionCache = knownFusionCache;

        mFusionIds = new FusionIdGenerator();
        mInvalidReasons = Lists.newArrayList();

        mSpecialFusions = null;
    }

    public boolean hasValidConfigData() { return mKnownFusionCache.hasValidData(); }

    public final KnownFusionCache getKnownFusionCache() { return mKnownFusionCache; }
    public final EnsemblDataCache getGeneTransCache() { return mGeneTransCache; }

    public void setSpecialFusions(final SpecialFusions specialFusions) { mSpecialFusions = specialFusions; }

    public static final String INVALID_REASON_ORIENTATION = "Orientation";
    public static final String INVALID_REASON_PHASING = "Unphased";
    public static final String INVALID_REASON_CODING_TYPE = "Coding";

    public int nextFusionId() { return mFusionIds.nextFusionId(); }
    public void resetIds() { mFusionIds.reset(); }

    public List<GeneFusion> findFusions(final List<BreakendGeneData> breakendGenes1, final List<BreakendGeneData> breakendGenes2)
    {
        List<GeneFusion> potentialFusions = Lists.newArrayList();

        if(!hasValidConfigData())
            return potentialFusions;

        for(BreakendGeneData startGene : breakendGenes1)
        {
            if(!processSvGeneDebug(startGene.geneName(), startGene.varId()))
                continue;

            // left is upstream, right is downstream
            boolean startUpstream = startGene.isUpstream();
            boolean startIsEnhancerRegion = mKnownFusionCache.withinEnhancerRegion(startGene.chromosome(), startGene.position());

            for(BreakendGeneData endGene : breakendGenes2)
            {
                if(!processSvGeneDebug(endGene.geneName(), endGene.varId()))
                    continue;

                boolean endUpstream = endGene.isUpstream();
                boolean endIsEnhancerRegion = mKnownFusionCache.withinEnhancerRegion(endGene.chromosome(), endGene.position());

                if(startIsEnhancerRegion || endIsEnhancerRegion)
                {
                    if(startIsEnhancerRegion && endIsEnhancerRegion)
                        continue;

                    mSpecialFusions.checkEnhancerFusion(startGene, endGene, potentialFusions);
                    continue;
                }

                if(startUpstream == endUpstream)
                {
                    if(LOG_INVALID_REASON && !mInvalidReasons.contains(INVALID_REASON_ORIENTATION))
                        mInvalidReasons.add(INVALID_REASON_ORIENTATION);

                    continue;
                }

                BreakendGeneData upGene = startUpstream ? startGene : endGene;
                BreakendGeneData downGene = !startUpstream ? startGene : endGene;

                boolean knownPair = mKnownFusionCache.hasKnownFusion(upGene.geneName(), downGene.geneName());
                boolean knownUnmappable3Pair = mKnownFusionCache.hasKnownUnmappable3Fusion(upGene.geneName(), downGene.geneName());

                for(BreakendTransData upstreamTrans : upGene.transcripts())
                {
                    if(!isValidUpstreamTranscript(upstreamTrans, !knownPair, true))
                    {
                        logInvalidReasonInfo(upstreamTrans, null, INVALID_REASON_CODING_TYPE, "invalid up trans");
                        continue;
                    }

                    for(BreakendTransData downstreamTrans : downGene.transcripts())
                    {
                        GeneFusion fusion;

                        if(knownUnmappable3Pair)
                        {
                            // no further conditions
                            fusion = new GeneFusion(upstreamTrans, downstreamTrans, true);
                            fusion.setId(nextFusionId());
                        }
                        else
                        {
                            if(!isValidDownstreamTranscript(downstreamTrans))
                            {
                                logInvalidReasonInfo(upstreamTrans, downstreamTrans, INVALID_REASON_CODING_TYPE, "invalid down trans");
                                continue;
                            }

                            boolean exonDelDupCandidate = upstreamTrans.transName().equals(downstreamTrans.transName())
                                    && mKnownFusionCache.isExonDelDupTrans(upstreamTrans.transName());

                            fusion = transcriptPairHasFusion(upstreamTrans, downstreamTrans, mConfig, knownPair, exonDelDupCandidate);
                        }

                        if(fusion == null)
                            continue;

                        fusion.setId(nextFusionId());
                        setKnownFusionType(fusion);
                        potentialFusions.add(fusion);
                    }
                }
            }
        }

        return potentialFusions;
    }

    private static void logInvalidReasonInfo(
            final BreakendTransData trans1, final BreakendTransData trans2, final String reasonType, final String reason)
    {
        if(!LOG_INVALID_REASON || !LNX_LOGGER.isTraceEnabled())
            return;

        if(trans2 == null)
            LNX_LOGGER.trace("transcript({}:{}) invalid({}: {})", trans1.geneName(), trans1.transName(), reasonType, reason);
        else
            LNX_LOGGER.trace("transcripts({}:{} and {}:{}) invalid({}: {})",
                    trans1.geneName(), trans1.transName(), trans2.geneName(), trans2.transName(), reasonType, reason);
    }

    public static boolean validFusionTranscript(final BreakendTransData transcript)
    {
        if(transcript.isUpstream())
            return isValidUpstreamTranscript(transcript, true, false);
        else
            return isValidDownstreamTranscript(transcript);
    }

    private static boolean isValidUpstreamTranscript(
            final BreakendTransData transcript, boolean requireUpstreamDisruptive, boolean requireUpstreamBiotypes)
    {
        // check any conditions which would preclude this transcript being a part of a fusion no matter the other end
        if(transcript.isPromoter())
            return false;

        if(requireUpstreamDisruptive && !transcript.isDisruptive())
            return false;

        if(requireUpstreamBiotypes && !REQUIRED_BIOTYPES.contains(transcript.bioType()))
            return false;

        return true;
    }

    private static boolean isValidDownstreamTranscript(final BreakendTransData transcript)
    {
        if(transcript.postCoding())
            return false;

        if(transcript.nonCoding())
            return false;

        if(transcript.exonCount() == 1)
            return false;

        return true;
    }

    public static GeneFusion checkFusionLogic(final BreakendTransData upstreamTrans, final BreakendTransData downstreamTrans, final FusionConfig config)
    {
        if(!isValidUpstreamTranscript(upstreamTrans, true, true))
        {
            logInvalidReasonInfo(upstreamTrans, downstreamTrans, INVALID_REASON_CODING_TYPE, "invalid up trans");
            return null;
        }
        else if(!isValidDownstreamTranscript(downstreamTrans))
        {
            logInvalidReasonInfo(upstreamTrans, downstreamTrans, INVALID_REASON_CODING_TYPE, "invalid down trans");
            return null;
        }

        return transcriptPairHasFusion(upstreamTrans, downstreamTrans, config, false, false);
    }

    private static GeneFusion transcriptPairHasFusion(
            final BreakendTransData upstreamTrans, final BreakendTransData downstreamTrans, final FusionConfig config,
            boolean isKnownPair, boolean exonDelDupCandidate)
    {
        // see SV Fusions document for permitted combinations
        boolean checkExactMatch = false;

        if(upstreamTrans.preCoding())
        {
            if(upstreamTrans.isExonic() && !downstreamTrans.isExonic())
            {
                logInvalidReasonInfo(
                        upstreamTrans, downstreamTrans, INVALID_REASON_CODING_TYPE, "precoding exonic to non-exonic");
                return null;
            }
            else if(downstreamTrans.isCoding() && !isKnownPair)
            {
                logInvalidReasonInfo(
                        upstreamTrans, downstreamTrans, INVALID_REASON_CODING_TYPE, "pre-coding to coding");
                return null;
            }
            else if(downstreamTrans.preCoding() && upstreamTrans.breakendGeneData().geneId().equals(downstreamTrans.breakendGeneData().geneId()))
            {
                // skip pre-coding to pre-coding within the same gene
                logInvalidReasonInfo(
                        upstreamTrans, downstreamTrans, INVALID_REASON_CODING_TYPE, "pre-coding to pre-coding");
                return null;
            }
        }
        else if(upstreamTrans.isCoding())
        {
            if(downstreamTrans.nonCoding())
            {
                logInvalidReasonInfo(upstreamTrans, downstreamTrans, INVALID_REASON_CODING_TYPE, "coding to non-coding");
                return null;
            }

            if(downstreamTrans.preCoding() && !isKnownPair)
            {
                logInvalidReasonInfo(upstreamTrans, downstreamTrans, INVALID_REASON_CODING_TYPE, "coding to pre-coding");
                return null;
            }

            if(upstreamTrans.isExonic())
            {
                // no restrictions on what this can fuse with

                // coding exon to coding exon will require phase adjustments to be exact
                checkExactMatch = downstreamTrans.isExonic();
            }
        }
        else if(upstreamTrans.nonCoding())
        {
            if(upstreamTrans.isExonic() && !downstreamTrans.isExonic() && !isKnownPair)
            {
                logInvalidReasonInfo(
                        upstreamTrans, downstreamTrans, INVALID_REASON_CODING_TYPE, "up non-coding exonic to down non-exonic");
                return null;
            }
            else if(downstreamTrans.isCoding() && !isKnownPair)
            {
                logInvalidReasonInfo(upstreamTrans, downstreamTrans, INVALID_REASON_CODING_TYPE, "up non-coding to down-coding");
                return null;
            }
        }

        if(isIrrelevantSameGene(upstreamTrans, downstreamTrans))
        {
            logInvalidReasonInfo(upstreamTrans, downstreamTrans, INVALID_REASON_CODING_TYPE, "irrelevant fusion");
            return null;
        }

        boolean phaseMatched = false;
        int phaseExonsSkippedUp = 0;
        int phaseExonsSkippedDown = 0;

        if(!checkExactMatch)
        {
            // all fusions to downstream exons may be excluded, but for now definitely exclude those which end in the last exon
            if(downstreamTrans.isExonic() && downstreamTrans.ExonDownstream == downstreamTrans.exonCount() && !downstreamTrans.preCoding())
            {
                logInvalidReasonInfo(
                        upstreamTrans, downstreamTrans, INVALID_REASON_CODING_TYPE, "downstream last exon");
                return null;
            }
        }

        if(checkExactMatch)
        {
            phaseMatched = exonToExonInPhase(upstreamTrans, downstreamTrans);

            if(!phaseMatched)
            {
                logInvalidReasonInfo(upstreamTrans, downstreamTrans, INVALID_REASON_PHASING, "exon-exon inexact phasing");
            }

            return new GeneFusion(upstreamTrans, downstreamTrans, phaseMatched);
        }
        else
        {
            // just check for a phasing match
            if(upstreamTrans.isExonic() && downstreamTrans.isExonic())
            {
                phaseMatched = ((upstreamTrans.preCoding() || upstreamTrans.nonCoding()) && downstreamTrans.preCoding())
                        || (upstreamTrans.postCoding() && downstreamTrans.postCoding());
            }
            else
            {
                phaseMatched = upstreamTrans.Phase == downstreamTrans.Phase;
            }

            if(!phaseMatched
            && (!upstreamTrans.breakendGeneData().geneId().equals(downstreamTrans.breakendGeneData().geneId()) || exonDelDupCandidate))
            {
                // check for a match within the alternative phasings from upstream and downstream of the breakend
                for(Map.Entry<Integer, Integer> altPhasing : upstreamTrans.getAlternativePhasing().entrySet())
                {
                    if(altPhasing.getKey() == downstreamTrans.Phase)
                    {
                        phaseMatched = true;
                        phaseExonsSkippedUp = altPhasing.getValue();
                        break;
                    }
                }

                if(!phaseMatched)
                {
                    for(Map.Entry<Integer, Integer> altPhasing : downstreamTrans.getAlternativePhasing().entrySet())
                    {
                        if(altPhasing.getKey() == upstreamTrans.Phase)
                        {
                            phaseMatched = true;
                            phaseExonsSkippedDown = altPhasing.getValue();
                            break;
                        }
                    }

                    if(!phaseMatched)
                    {
                        for(Map.Entry<Integer, Integer> altPhasingUp : upstreamTrans.getAlternativePhasing().entrySet())
                        {
                            for(Map.Entry<Integer, Integer> altPhasingDown : downstreamTrans.getAlternativePhasing().entrySet())
                            {
                                if(altPhasingUp.getKey() == altPhasingDown.getKey())
                                {
                                    phaseMatched = true;
                                    phaseExonsSkippedUp = altPhasingUp.getValue();
                                    phaseExonsSkippedDown = altPhasingDown.getValue();
                                    break;
                                }
                            }
                        }
                    }
                }

                // look for any match between the 2 sets of alt-phasings
            }

            // moving past an exon into the intron to phase-match is not considered as as skipping an exon
            if(upstreamTrans.isExonic() && phaseExonsSkippedUp == 1)
                phaseExonsSkippedUp = 0;

            if(downstreamTrans.isExonic() && phaseExonsSkippedDown == 1)
                phaseExonsSkippedDown = 0;

            if(!phaseMatched)
            {
                logInvalidReasonInfo(upstreamTrans, downstreamTrans, INVALID_REASON_PHASING, "inexact unphased");
            }

            GeneFusion fusion = new GeneFusion(upstreamTrans, downstreamTrans, phaseMatched);
            fusion.setExonsSkipped(phaseExonsSkippedUp, phaseExonsSkippedDown);
            return fusion;
        }
    }

    private static boolean exonToExonInPhase(final BreakendTransData upTrans, final BreakendTransData downTrans)
    {
        // check phasing and offset since exon start or coding start
        int upPhase = upTrans.ExonicBasePhase;
        int downPhase = downTrans.ExonicBasePhase;

        if(upPhase == PHASE_NONE && downPhase == PHASE_NONE)
            return true;

        return tickPhaseForward(upPhase) == downPhase;
    }

    public static boolean isIrrelevantSameGene(final BreakendTransData upTrans, final BreakendTransData downTrans)
    {
        if(!upTrans.geneName().equals(downTrans.geneName()))
            return false;

        // skip fusions between different transcripts in the same gene,
        if(!upTrans.transName().equals(downTrans.transName()))
            return true;

        if(upTrans.nonCoding())
            return true;

        // skip fusions within the same intron
        if(upTrans.isIntronic() && downTrans.isIntronic() && upTrans.ExonUpstream == downTrans.ExonUpstream)
            return true;

        return false;
    }

    public GeneFusion findTopReportableFusion(final List<GeneFusion> fusions)
    {
        // find candidate reportable fusions, and then set protein domain info for these
        final List<GeneFusion> candidateReportable = Lists.newArrayList();

        for(GeneFusion fusion : fusions)
        {
            List<FusionReportableReason> reportabilityReasons = determineReportability(fusion);

            fusion.setReportableReasons(reportabilityReasons);

            if(!reportabilityReasons.isEmpty())
                continue;

            candidateReportable.add(fusion);
        }

        if(candidateReportable.isEmpty())
        {
            return findTopPriorityFusion(fusions);
        }

        GeneFusion reportableFusion = findTopPriorityFusion(candidateReportable);

        if(reportableFusion != null)
        {
            if(checkProteinDomains(reportableFusion.knownType()))
            {
                // check impact on protein regions
                setFusionProteinFeatures(reportableFusion);

                if(validProteinDomains(reportableFusion))
                    reportableFusion.setReportable(true);
                else
                    reportableFusion.addReportableReason(PROTEIN_DOMAINS);
            }
            else
            {
                reportableFusion.setReportable(true);
            }
        }

        return reportableFusion;
    }

    public void setFusionProteinFeatures(final GeneFusion fusion)
    {
        if(fusion.proteinFeaturesSet())
            return;

        fusion.setProteinFeaturesSet();

        final BreakendTransData downTrans = fusion.downstreamTrans();

        if(downTrans.nonCoding())
            return;

        if(fusion.knownType() == ENHANCER_KNOWN_PAIR || fusion.knownType() == ENHANCER_PROMISCUOUS)
        {
            // ignore proteins lost for downstream transcripts since the IG region functions as a promotor
            if(downTrans.postCoding())
                return;
        }

        final List<TranscriptProteinData> transProteinData = mGeneTransCache.getTranscriptProteinDataMap().get(downTrans.transId());

        if(transProteinData == null || transProteinData.isEmpty())
            return;

        List<String> processedFeatures = Lists.newArrayList();

        for(int i = 0; i < transProteinData.size(); ++i)
        {
            final TranscriptProteinData pfData = transProteinData.get(i);
            final String feature = pfData.HitDescription;

            if(processedFeatures.contains(feature))
                continue;

            // find start and end across all entries matching this feature
            int featureStart = pfData.SeqStart;
            int featureEnd = pfData.SeqEnd;

            for(int j = i + 1; j < transProteinData.size(); ++j)
            {
                if(transProteinData.get(j).HitDescription.equals(feature))
                    featureEnd = max(transProteinData.get(j).SeqEnd, featureEnd);
            }

            boolean pfPreserved = proteinFeaturePreserved(downTrans, true, featureStart, featureEnd);

            if(!pfPreserved && downTrans.breakendGeneData().geneId().equals(fusion.upstreamTrans().breakendGeneData().geneId()))
            {
                // for same gene fusions, check whether the upstream transcript section preserves this feature
                pfPreserved = proteinFeaturePreserved(fusion.upstreamTrans(), false, featureStart, featureEnd);
            }

            downTrans.addProteinFeature(feature, pfPreserved);

            processedFeatures.add(feature);
        }
    }

    private static boolean proteinFeaturePreserved(
            final BreakendTransData transcript, boolean isDownstream, int featureStart, int featureEnd)
    {
        boolean featurePreserved;

        if(transcript.preCoding())
        {
            featurePreserved = isDownstream;
        }
        else if(transcript.postCoding())
        {
            featurePreserved = !isDownstream;
        }
        else
        {
            if(isDownstream)
            {
                // coding must start before the start of the feature for it to be preserved
                int featureCodingBaseStart = featureStart * 3 - 2; // adjusted for start of codon
                int svCodingBaseStart = transcript.CodingBases;
                featurePreserved = (featureCodingBaseStart >= svCodingBaseStart);
            }
            else
            {
                int svCodingBaseEnd = transcript.CodingBases;
                int featureCodingBaseEnd = featureEnd * 3;
                featurePreserved = (featureCodingBaseEnd <= svCodingBaseEnd);
            }
        }

        return featurePreserved;
    }

    private void setKnownFusionType(final GeneFusion geneFusion)
    {
        String upGene = geneFusion.transcripts()[FS_UP].geneName();
        String downGene = geneFusion.transcripts()[FS_DOWN].geneName();

        if(mKnownFusionCache.hasKnownFusion(upGene, downGene))
        {
            geneFusion.setKnownType(KNOWN_PAIR);
            return;
        }

        if(upGene.equals(downGene))
        {
            if(mKnownFusionCache.withinKnownExonRanges(
                    EXON_DEL_DUP, geneFusion.transcripts()[FS_UP].transName(),
                    geneFusion.getBreakendExon(true), geneFusion.getFusedExon(true),
                    geneFusion.getBreakendExon(false), geneFusion.getFusedExon(false)))
            {
                geneFusion.setKnownType(EXON_DEL_DUP);
                geneFusion.setKnownExons();
                return;
            }

            // cannot be anything else, including promiscuous
            geneFusion.setKnownType(NONE);
            return;
        }

        // boolean requiresExonRange = false;

        if(mKnownFusionCache.hasPromiscuousThreeGene(downGene))
        {
            geneFusion.setKnownType(PROMISCUOUS_3);
            geneFusion.isPromiscuous()[FS_DOWN] = true;

            checkHighlyPromiscuousAndExonRange(geneFusion, downGene, false);

            /*
            requiresExonRange = mKnownFusionCache.requiresPromiscuousExonRange(PROMISCUOUS_3, transName);

            if(mKnownFusionCache.withinPromiscuousExonRange(
                    PROMISCUOUS_3, transName, geneFusion.getBreakendExon(false), geneFusion.getFusedExon(false)))
            {
                geneFusion.setKnownExons();
            }
            */
        }

        if(mKnownFusionCache.hasPromiscuousFiveGene(upGene))
        {
            // will override promiscuous 3 but will show as PROM_BOTH in subsequent output
            geneFusion.setKnownType(PROMISCUOUS_5);
            geneFusion.isPromiscuous()[FS_UP] = true;

            checkHighlyPromiscuousAndExonRange(geneFusion, upGene, true);

            /*
            String transName = geneFusion.transcripts()[FS_UP].transName();
            requiresExonRange = mKnownFusionCache.requiresPromiscuousExonRange(PROMISCUOUS_5, transName);

            if(mKnownFusionCache.withinPromiscuousExonRange(
                    PROMISCUOUS_5, transName, geneFusion.getBreakendExon(true), geneFusion.getFusedExon(true)))
            {
                geneFusion.setKnownExons();
            }
            */
        }

        /*
        if(geneFusion.knownType() == PROMISCUOUS_5 || geneFusion.knownType() == PROMISCUOUS_3)
        {
            if(mKnownFusionCache.isHighImpactPromiscuous(geneFusion.knownType(), geneFusion.geneName(FS_UP), geneFusion.geneName(FS_DOWN))
            && (!requiresExonRange || geneFusion.knownExons()))
            {
                geneFusion.setHighImpactPromiscuous();
            }
        }
        */
    }

    private void checkHighlyPromiscuousAndExonRange(final GeneFusion geneFusion, final String geneName, boolean isFiveGene)
    {
        List<KnownFusionData> knownDataList = mKnownFusionCache.getDataByType(isFiveGene ? PROMISCUOUS_5 : PROMISCUOUS_3);

        if(knownDataList == null)
            return;

        KnownFusionData knownFusionData = knownDataList.stream()
                .filter(x -> isFiveGene ? x.FiveGene.equals(geneName) : x.ThreeGene.equals(geneName)).findFirst().orElse(null);

        if(knownFusionData == null)
            return;

        boolean requireInKnownExons = false;

        int[] knownExonRange = isFiveGene ? knownFusionData.fiveGeneExonRange() : knownFusionData.threeGeneExonRange();

        if(knownExonRange[SE_START] >= 1)
        {
            String transName = isFiveGene ? geneFusion.transcripts()[FS_UP].transName() : geneFusion.transcripts()[FS_DOWN].transName();

            if(!knownFusionData.specificExonsTransName().equals(transName))
                return;

            requireInKnownExons = true;

            int breakendExon = geneFusion.getBreakendExon(isFiveGene);
            int fusedExon = geneFusion.getFusedExon(isFiveGene);

            if(breakendExon >= knownExonRange[SE_START] && breakendExon <= knownExonRange[SE_END]
            && fusedExon >= knownExonRange[SE_START] && fusedExon <= knownExonRange[SE_END])
            {
                geneFusion.setKnownExons();
            }
        }

        if(knownFusionData.isHighImpactPromiscuous())
        {
            if((requireInKnownExons && geneFusion.knownExons()) || !requireInKnownExons)
                geneFusion.setHighImpactPromiscuous();
        }
    }
}
