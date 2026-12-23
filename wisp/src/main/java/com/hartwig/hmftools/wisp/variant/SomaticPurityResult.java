package com.hartwig.hmftools.wisp.variant;

import static java.lang.String.format;

import static com.hartwig.hmftools.common.utils.file.FileDelimiters.TSV_DELIM;
import static com.hartwig.hmftools.wisp.common.DetectionResult.FALSE;
import static com.hartwig.hmftools.wisp.common.DetectionResult.NA;
import static com.hartwig.hmftools.wisp.common.DetectionResult.TRUE;
import static com.hartwig.hmftools.wisp.WispConstants.LOW_PROBABILITY;
import static com.hartwig.hmftools.wisp.ResultsWriter.formatProbabilityValue;
import static com.hartwig.hmftools.wisp.ResultsWriter.formatPurityValue;
import static com.hartwig.hmftools.wisp.common.DetectionResult.calcDetectionResult;

import java.util.StringJoiner;
import java.util.stream.Collectors;

import com.hartwig.hmftools.wisp.common.DetectionResult;
import com.hartwig.hmftools.wisp.ResultsWriter;

public class SomaticPurityResult
{
    public final int TotalVariants;
    public final FragmentTotals FragTotals; // used in purity fit - passes filters and either avg qual > threshold or has no allele fragments
    public final UmiTypeCounts UmiCounts;
    public final PurityCalcData PurityCalcs;
    public final boolean CapMaxTumorCopyNumber;
    public final SnvFitStatus Status;

    private String mOutlierVariantInfo;
    private double mMosaicFragments;
    private double mMosaicDualFragments;

    public static final SomaticPurityResult INVALID_RESULT = new SomaticPurityResult(
            SnvFitStatus.INVALID, false, 0, new FragmentTotals(),
            UmiTypeCounts.NO_UMI_COUNTS, new PurityCalcData());

    public SomaticPurityResult(
            final SnvFitStatus status, boolean capMaxTumorCopyNumber, int totalVariants, final FragmentTotals fragmentTotals,
            final UmiTypeCounts umiTypeCounts, final PurityCalcData purityCalcData)
    {
        TotalVariants = totalVariants;
        FragTotals = fragmentTotals;
        UmiCounts = umiTypeCounts;
        PurityCalcs = purityCalcData;
        CapMaxTumorCopyNumber = capMaxTumorCopyNumber;
        Status = status;

        mOutlierVariantInfo = "";
        mMosaicFragments = 0;
        mMosaicDualFragments = 0;
    }

    private DetectionResult formatDetectionResult()
    {
        if(calcDetectionResult(PurityCalcs.PurityEstimate, PurityCalcs.LodPurityEstimate) == NA)
            return NA;

        return PurityCalcs.Probability < LOW_PROBABILITY ? TRUE : FALSE;
    }

    public boolean mrdDetected()
    {
        return PurityCalcs.PurityEstimate > PurityCalcs.LodPurityEstimate || PurityCalcs.DualProbability < LOW_PROBABILITY;
    }

    public void setOutlierVariantInfo(final String outlierVariantInfo) { mOutlierVariantInfo = outlierVariantInfo; }
    public String outlierVariantInfo() { return mOutlierVariantInfo; }

    public void setMosaicFragments(double fragments, double dualFragments)
    {
        mMosaicFragments = fragments;
        mMosaicDualFragments = dualFragments;
    }

    public double mosaicFragments() { return mMosaicFragments; }
    public double mosaicDualFragments() { return mMosaicDualFragments; }

    public static String header()
    {
        StringJoiner sj = new StringJoiner(TSV_DELIM);
        sj.add("SNV_MRD");
        sj.add("SNVStatus");
        sj.add("TotalVariants");
        sj.add("CalcVariants");
        sj.add("SNVPurity");
        sj.add("RawSNVPurity");
        sj.add("SNVPValue");
        sj.add("SNVPurityLow");
        sj.add("SNVPurityHigh");
        sj.add("ClonalMethod");
        sj.add("Frag1Variants");
        sj.add("Frag2PlusVariants");
        sj.add("ClonalPeakVariants");
        sj.add("ClonalInfo");
        sj.add("DualSNVPValue");
        sj.add("SNVLod");
        sj.add("DualSNVLod");
        sj.add("TotalFragments");
        sj.add("TotalDual");
        sj.add("AlleleFragments");
        sj.add("AlleleDual");
        sj.add("WeightedAvgDepth");
        sj.add("WeightedAvgVCN");
        sj.add("WeightedAvgCN");
        sj.add("OutlierVariants");
        sj.add("CappedTumorCopyNumber");
        sj.add("ErrorRate");
        sj.add("RawBqrErrorRate");
        sj.add("BqrThreshold");
        sj.add("BqrExtraInfo");
        sj.add("MosaicFragments");
        sj.add("MosaicDualFragments");
        return sj.toString();
    }

    public String toTsv()
    {
        StringJoiner sj = new StringJoiner(TSV_DELIM);
        sj.add(formatDetectionResult().toString());
        sj.add(String.valueOf(Status));
        sj.add(format("%d", TotalVariants));
        sj.add(format("%d", FragTotals.variantCount()));
        sj.add(formatPurityValue(PurityCalcs.PurityEstimate));
        sj.add(formatPurityValue(PurityCalcs.RawPurityEstimate));
        sj.add(formatProbabilityValue(PurityCalcs.Probability));
        sj.add(formatPurityValue(PurityCalcs.PurityRangeLow));
        sj.add(formatPurityValue(PurityCalcs.PurityRangeHigh));
        sj.add(String.valueOf(PurityCalcs.Clonality.Method));

        sj.add(format("%d", FragTotals.oneFragmentCount()));
        sj.add(format("%d", FragTotals.twoPlusCount()));
        sj.add(format("%d", PurityCalcs.Clonality.VariantCount));
        sj.add(PurityCalcs.Clonality.ExtraInfo);
        sj.add(formatProbabilityValue(PurityCalcs.DualProbability));
        sj.add(formatPurityValue(PurityCalcs.LodPurityEstimate));
        sj.add(formatPurityValue(PurityCalcs.DualLodPurityEstimate));

        sj.add(format("%d", FragTotals.sampleDepthTotal()));
        sj.add(format("%d", UmiCounts.TotalDual));
        sj.add(format("%d", FragTotals.sampleAdTotal()));
        sj.add(format("%d", UmiCounts.AlleleDual));
        sj.add(format("%.1f", FragTotals.weightedSampleDepth()));
        sj.add(format("%.1f", FragTotals.weightedVariantCopyNumber()));
        sj.add(format("%.1f", FragTotals.weightedCopyNumber()));

        sj.add(mOutlierVariantInfo);
        sj.add(Boolean.toString(CapMaxTumorCopyNumber));

        sj.add(format("%4.3e", PurityCalcs.ErrorRate));
        sj.add(format("%4.3e", PurityCalcs.RawBqrErrorRate));
        sj.add(format("%d", PurityCalcs.BqrQualThreshold));
        String bqrDataStr = PurityCalcs.BqrExtraInfo.stream().collect(Collectors.joining(";"));
        sj.add(bqrDataStr);

        sj.add(format("%.1f", mMosaicFragments));
        sj.add(format("%.1f", mMosaicDualFragments));

        return sj.toString();
    }
}
