package com.hartwig.hmftools.esvee.prep;

import static java.lang.Math.abs;
import static java.lang.Math.floor;
import static java.lang.Math.max;
import static java.lang.Math.min;
import static java.lang.Math.pow;
import static java.lang.String.format;

import static com.hartwig.hmftools.common.bam.SamRecordUtils.ALIGNMENT_SCORE_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.MATE_CIGAR_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.NUM_MUTATONS_ATTRIBUTE;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.inferredInsertSizeAbs;
import static com.hartwig.hmftools.common.bam.SamRecordUtils.mateUnmapped;
import static com.hartwig.hmftools.common.codon.Nucleotides.DNA_N_BYTE;
import static com.hartwig.hmftools.common.sv.LineElements.LINE_POLY_AT_REQ;
import static com.hartwig.hmftools.common.utils.Arrays.copyArray;
import static com.hartwig.hmftools.esvee.common.CommonUtils.aboveMinQual;
import static com.hartwig.hmftools.esvee.common.CommonUtils.belowMinQual;
import static com.hartwig.hmftools.esvee.common.CommonUtils.isDiscordantFragment;
import static com.hartwig.hmftools.esvee.common.SvConstants.MIN_INDEL_SUPPORT_LENGTH;
import static com.hartwig.hmftools.esvee.common.SvConstants.isIllumina;
import static com.hartwig.hmftools.esvee.common.SvConstants.maxConcordantFragmentLength;
import static com.hartwig.hmftools.esvee.prep.PrepConstants.MAX_SOFT_CLIP_LOW_QUAL_COUNT;
import static com.hartwig.hmftools.esvee.prep.PrepConstants.MIN_CALC_ALIGNMENT_SCORE_SUPP;
import static com.hartwig.hmftools.esvee.prep.PrepConstants.MIN_CALC_ALIGNMENT_SCORE_SUPP_LENIENT;
import static com.hartwig.hmftools.esvee.prep.PrepConstants.MIN_SUPP_CALC_ALIGNMENT_SCORE;
import static com.hartwig.hmftools.esvee.prep.PrepConstants.POLY_G_C_LENGTH;
import static com.hartwig.hmftools.esvee.prep.PrepConstants.REPEAT_BREAK_CHECK_LENGTH;
import static com.hartwig.hmftools.esvee.prep.PrepConstants.REPEAT_BREAK_MIN_MAP_QUAL;
import static com.hartwig.hmftools.esvee.prep.PrepConstants.REPEAT_BREAK_MIN_SC_LENGTH;
import static com.hartwig.hmftools.esvee.prep.PrepConstants.SUPP_SHORT_ALIGNMENT_MIN_MAP_QUAL;

import static htsjdk.samtools.CigarOperator.M;

import java.util.List;

import com.hartwig.hmftools.common.codon.Nucleotides;
import com.hartwig.hmftools.common.utils.StartEndPair;
import com.hartwig.hmftools.esvee.assembly.types.RepeatInfo;
import com.hartwig.hmftools.esvee.prep.types.PrepRead;
import com.hartwig.hmftools.esvee.prep.types.ReadFilterConfig;
import com.hartwig.hmftools.esvee.prep.types.ReadFilterType;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMRecord;

public class ReadFilters
{
    private final ReadFilterConfig mConfig;

    public ReadFilters(final ReadFilterConfig config)
    {
        mConfig = config;
    }

    public ReadFilterConfig config() { return mConfig; }

    private static final int MIN_CHECK_SC_BASES = min(LINE_POLY_AT_REQ, POLY_G_C_LENGTH);

    public boolean ignoreRead(final SAMRecord record, boolean hasLineTail)
    {
        // ignore reads with the majority of bases low qual - the assembly routine has this same check for now
        if(!hasLineTail && filterLowQualRead(record))
            return true;

        if(hasPolyGSoftClip(record))
            return true;

        if(filterPoorMappedSupplementary(record))
            return true;

        if(!record.getReadPairedFlag())
            return false;

        // ignore local, non-chimeric, locally-aligned reads
        if(record.getSupplementaryAlignmentFlag() || record.getCigar().getCigarElements().size() > 1)
            return false;

        // invalid cigar
        if(record.getCigar().getCigarElements().stream().noneMatch(x -> x.getOperator() == M))
            return false;

        if(record.getReadUnmappedFlag() || mateUnmapped(record))
            return false;

        if(isChimericRead(record, mConfig))
            return false;

        String mateCigarStr = record.getStringAttribute(MATE_CIGAR_ATTRIBUTE);

        if(mateCigarStr != null && mateCigarStr.equals(format("%dM", record.getReadBases().length)))
            return true;

        return false;
    }

    public static boolean filterPoorMappedSupplementary(final SAMRecord read)
    {
        if(!read.getSupplementaryAlignmentFlag())
            return false;

        int alignmentThreshold = PrepConfig.ApplyLenientInsertSizeAndSuppAlignScoreFilters
                ? MIN_CALC_ALIGNMENT_SCORE_SUPP_LENIENT : MIN_CALC_ALIGNMENT_SCORE_SUPP;

        int alignedLength = read.getCigar().getCigarElements().stream().filter(x -> x.getOperator() == M).mapToInt(x -> x.getLength()).sum();

        boolean hasLowMapQual = read.getMappingQuality() < SUPP_SHORT_ALIGNMENT_MIN_MAP_QUAL;

        if(alignedLength < alignmentThreshold && hasLowMapQual)
            return true;

        double adjustedAlignScore = calcRepeatTrimmedAlignmentScore(read, alignedLength, alignmentThreshold, true);

        if(adjustedAlignScore < alignmentThreshold && hasLowMapQual)
            return true;

        // very short repetitive section trigger this rule even if map qual is higher
        return adjustedAlignScore < MIN_SUPP_CALC_ALIGNMENT_SCORE;
    }

    public static boolean hasPolyGSoftClip(final SAMRecord record)
    {
        List<CigarElement> cigarElements = record.getCigar().getCigarElements();

        if(cigarElements.size() <= 1)
            return false;

        int baseLength = record.getReadBases().length;

        for(StartEndPair se : StartEndPair.values())
        {
            boolean fromStart = se.isStart();
            CigarElement element = fromStart ? cigarElements.get(0) : cigarElements.get(cigarElements.size() - 1);

            if(element.getOperator() != CigarOperator.S)
                continue;

            int scBaseCount = element.getLength();

            if(scBaseCount < POLY_G_C_LENGTH)
                continue;

            // 20 bases, soft-clip length = 10, then either 0-9 or 10-19
            int scStart = fromStart ? 0 : baseLength - scBaseCount;
            int scEnd = scStart + scBaseCount - 1;

            int gCount = 0;
            int cCount = 0;

            for(int i = scStart; i <= scEnd; ++i)
            {
                if(record.getReadBases()[i] == 'G')
                {
                    ++gCount;
                    cCount = 0;
                }
                else if(record.getReadBases()[i] == 'C')
                {
                    ++cCount;
                    gCount = 0;
                }
                else
                {
                    cCount = 0;
                    gCount = 0;
                }

                if(cCount >= POLY_G_C_LENGTH || gCount >= POLY_G_C_LENGTH)
                    return true;
            }
        }

        return false;
    }

    public static boolean filterLowQualRead(final SAMRecord read)
    {
        return filterLowQualRead(read, 0.5);
    }

    public static boolean filterLowQualRead(final SAMRecord read, double maxPermittedLowPercent)
    {
        if(!isIllumina())
            return false;

        // filter any read with 50% + bases classified as low qual or any invalid base
        int baseLength = read.getReadBases().length;
        int qualCountThreshold = (int)floor(baseLength * maxPermittedLowPercent) + 1;
        int lowQualCount = 0;

        for(int i = 0; i < baseLength; ++i)
        {
            if(Nucleotides.baseIndex(read.getReadBases()[i]) < 0)
                read.getReadBases()[i] = DNA_N_BYTE; // simplifies usage downstream in assembly for other non-standard letters

            if(belowMinQual(read.getBaseQualities()[i]))
            {
                ++lowQualCount;

                if(lowQualCount >= qualCountThreshold)
                    return true;
            }
            else
            {
                // exit early if majority will be high-qual
                int highQualCount = i + 1 - lowQualCount;
                if(highQualCount >= qualCountThreshold)
                    return false;
            }
        }

        return false;
    }

    public boolean isCandidateSupportingRead(final PrepRead read)
    {
        if(isChimericRead(read.record(), mConfig))
            return true;

        // or with any amount of soft or hard clipping or a long INDEL
        return read.isLeftClipped() || read.isRightClipped() || read.maxIndelLength() >= MIN_INDEL_SUPPORT_LENGTH;
    }

    public static boolean isChimericRead(final SAMRecord record, final ReadFilterConfig config)
    {
        // only difference from the common discordant fragment method is that reads with unmapped mates are also captured
        // an unmapped mate
        if(mateUnmapped(record))
            return true;

        return isDiscordantFragment(record, maxConcordantFragmentLength(config.observedFragLengthMax()), null);
    }

    public void checkFilters(final PrepRead read)
    {
        // check each filter type that would prevent a read being used to establish a junction
        // NOTE: must check all filters (ie no early) exits since the state of some are subsequently used (eg map-qual & poly-G)
        int alignedBases = read.alignedBaseLength();

        SAMRecord record = read.record();

        if(alignedBases < mConfig.MinAlignmentBases)
            read.addFilter(ReadFilterType.MIN_ALIGN_MATCH);

        if(read.record().getMappingQuality() < mConfig.MinMapQuality)
            read.addFilter(ReadFilterType.MIN_MAP_QUAL);

        if(record.getReadPairedFlag() && !mateUnmapped(record) && !record.getReadUnmappedFlag())
        {
            int insertAlignmentOverlap = abs(inferredInsertSizeAbs(record) - alignedBases);

            if(insertAlignmentOverlap < mConfig.MinInsertAlignmentOverlap)
                read.addFilter(ReadFilterType.INSERT_MAP_OVERLAP);
        }

        // check length and quality of soft-clipped bases if not an INDEL
        int scLeft = read.leftClipLength();
        int scRight = read.rightClipLength();

        // require a minimum soft-clip length, other than line reads
        if(!read.hasLineTail() && scLeft < mConfig.MinSoftClipLength && scRight < mConfig.MinSoftClipLength)
        {
            // a read with an indel junction does not need to meet the min soft-clip length condition
            if(read.maxIndelLength() < mConfig.MinIndelLength)
                read.addFilter(ReadFilterType.SOFT_CLIP_LENGTH);
        }

        // base qual in soft clip
        if(scLeft > 0 || scRight > 0)
        {
            final byte[] baseQualities = record.getBaseQualities();
            boolean useLeftClip = scLeft > scRight;
            int scRangeStart = useLeftClip ? 0 : baseQualities.length - scRight;
            int scRangeEnd = useLeftClip ? scLeft : baseQualities.length;
            int scLength = useLeftClip ? scLeft : scRight;

            int aboveQual = 0;
            byte[] scBaseArray = scLength >= MIN_CHECK_SC_BASES ? new byte[scLength] : null;

            int scIndex = 0;
            for(int i = scRangeStart; i < scRangeEnd; ++i)
            {
                if(aboveMinQual(baseQualities[i]))
                    ++aboveQual;

                if(scBaseArray != null)
                    scBaseArray[scIndex++] = record.getReadBases()[i];
            }

            if(!read.hasLineTail() && aboveQual / (double)scLength < mConfig.MinSoftClipHighQualPerc)
            {
                read.addFilter(ReadFilterType.SOFT_CLIP_BASE_QUAL);

                // additional check to exclude a read from any use
                int lowQualCount = scLength - aboveQual;

                if(lowQualCount >= MAX_SOFT_CLIP_LOW_QUAL_COUNT)
                    read.addFilter(ReadFilterType.SOFT_CLIP_LOW_BASE_QUAL);
            }

            // check for poly G/C inserts, then a break in a repetitive section, then poly A/T mobile line insertion
            if(!read.hasFilter(ReadFilterType.SOFT_CLIP_LENGTH))
            {
                if((record.getMappingQuality() < REPEAT_BREAK_MIN_MAP_QUAL || scLength < REPEAT_BREAK_MIN_SC_LENGTH)
                && isRepetitiveSectionBreak(record.getReadBases(), useLeftClip, scLength))
                {
                    read.addFilter(ReadFilterType.BREAK_IN_REPEAT);
                }
            }
        }
    }

    public static boolean isRepetitiveSectionBreak(final byte[] readBases, boolean leftClipped, int scLength)
    {
        int readLength = readBases.length;

        int startIndex;

        if(leftClipped)
        {
            // 0-9 sc bases, length = 10, checked range is 4-9 and 10-17
            startIndex = max(scLength - REPEAT_BREAK_CHECK_LENGTH, 0);
        }
        else
        {
            // 91-100 sc bases, length = 10, checked range 83-90 and 91-96
            startIndex = max(readLength - scLength - REPEAT_BREAK_CHECK_LENGTH, 0);
        }

        int endIndex = min(startIndex + REPEAT_BREAK_CHECK_LENGTH + REPEAT_BREAK_CHECK_LENGTH, readLength);

        if(endIndex - startIndex < REPEAT_BREAK_CHECK_LENGTH + REPEAT_BREAK_CHECK_LENGTH)
            return false;

        byte firstBase = readBases[startIndex];

        boolean allMatch = true;

        for(int i = startIndex + 1; i < endIndex; ++i)
        {
            if(readBases[i] != firstBase)
            {
                allMatch = false;
                break;
            }
        }

        if(allMatch)
            return true;

        byte secondBase = readBases[startIndex + 1];
        allMatch = true;

        for(int i = startIndex + 2; i < endIndex - 1; i += 2)
        {
            if(readBases[i] != firstBase || readBases[i + 1] != secondBase)
            {
                allMatch = false;
                break;
            }
        }

        if(allMatch)
            return true;

        byte thirdBase = readBases[startIndex + 2];
        allMatch = true;

        for(int i = startIndex + 3; i < endIndex - 2; i += 3)
        {
            if(readBases[i] != firstBase || readBases[i + 1] != secondBase || readBases[i + 2] != thirdBase)
            {
                allMatch = false;
                break;
            }
        }

        return allMatch;
    }

    public static boolean aboveRepeatTrimmedAlignmentThreshold(final PrepRead read, final int minLength, boolean applyPowerAdjust)
    {
        double adjustedAlignScore = calcRepeatTrimmedAlignmentScore(read, minLength, applyPowerAdjust);

        return adjustedAlignScore >= minLength;
    }

    public static double calcRepeatTrimmedAlignmentScore(final PrepRead read, final int minLength, boolean applyPowerAdjust)
    {
        return calcRepeatTrimmedAlignmentScore(read.record(), read.alignedBaseLength(), minLength, applyPowerAdjust);
    }

    public static double calcRepeatTrimmedAlignmentScore(
            final SAMRecord read, int alignedLength, final int minLength, boolean applyPowerAdjust)
    {
        // at least one junction supporting read with [AS - Len + TrimmedLen] * (AS/SUM(M))^2 > 50
        int readIndex = 0;

        if(alignedLength < minLength)
            return -1;

        byte[] alignedBases = new byte[alignedLength];
        int alignedIndex = 0;

        for(CigarElement element : read.getCigar().getCigarElements())
        {
            if(element.getOperator() == M)
            {
                copyArray(read.getReadBases(), alignedBases, readIndex, readIndex + element.getLength(), alignedIndex);
                alignedIndex += element.getLength();
            }

            if(element.getOperator().consumesReadBases())
                readIndex += element.getLength();
        }

        List<RepeatInfo> repeats = RepeatInfo.findRepeats(alignedBases);

        int repeatReduction = 0;

        if(repeats != null)
        {
            for(RepeatInfo repeatInfo : repeats)
            {
                // each repeat only counts twice at most and other bases will detract the aligned score
                repeatReduction += max(repeatInfo.Count - 2, 0) * repeatInfo.Bases.length();
            }
        }

        int alignmentScore = 0;

        if(read.hasAttribute(ALIGNMENT_SCORE_ATTRIBUTE))
        {
            alignmentScore = read.getIntegerAttribute(ALIGNMENT_SCORE_ATTRIBUTE).intValue();
        }
        else
        {
            alignmentScore = alignedLength;

            if(read.hasAttribute(NUM_MUTATONS_ATTRIBUTE))
                alignmentScore -= read.getIntegerAttribute(NUM_MUTATONS_ATTRIBUTE).intValue();
        }

        double adjustedAlignScore = (alignmentScore - repeatReduction);

        if(applyPowerAdjust)
            adjustedAlignScore *= pow(alignmentScore / (double)alignedLength, 2);

        return adjustedAlignScore;
    }
}
