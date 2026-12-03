package com.hartwig.hmftools.qsee.feature.category;

import static com.hartwig.hmftools.common.genome.refgenome.RefGenomeConstants.MB_PER_GENOME;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.CONTAMINATION;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.DELETED_GENES;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.LOH_PERCENT;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.PLOIDY;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.PURITY;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.TINC;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.TMB_MS_INDELS;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.TMB_SMALL_VARIANTS;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.TMB_STRUCTURAL_VARIANTS;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.UNSUPPORTED_CN_SEGMENTS;
import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.putFeature;

import java.io.IOException;
import java.util.EnumMap;
import java.util.List;
import java.util.Set;

import com.google.common.annotations.VisibleForTesting;
import com.hartwig.hmftools.common.purple.FittedPurity;
import com.hartwig.hmftools.common.purple.PurityContext;
import com.hartwig.hmftools.common.purple.PurityContextFile;
import com.hartwig.hmftools.common.purple.PurplePurity;
import com.hartwig.hmftools.common.purple.PurpleQC;
import com.hartwig.hmftools.common.purple.PurpleQCFile;
import com.hartwig.hmftools.common.purple.PurpleQCStatus;
import com.hartwig.hmftools.qsee.QseeConfig;
import com.hartwig.hmftools.qsee.common.SampleType;
import com.hartwig.hmftools.qsee.feature.CategoryPrep;
import com.hartwig.hmftools.qsee.feature.Feature;
import com.hartwig.hmftools.qsee.feature.SourceTool;
import com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature;
import com.hartwig.hmftools.qsee.status.PurpleQCStatusConverter;
import com.hartwig.hmftools.qsee.status.QcStatus;
import com.hartwig.hmftools.qsee.status.QcStatusType;
import com.hartwig.hmftools.qsee.threshold.ThresholdRegistry;

import org.jetbrains.annotations.NotNull;

public class SummaryTablePurplePrep implements CategoryPrep
{
    private final QseeConfig mConfig;

    private static final SourceTool SOURCE_TOOL = SourceTool.PURPLE;

    public SummaryTablePurplePrep(QseeConfig config) { mConfig = config; }

    public SourceTool sourceTool() { return SOURCE_TOOL; }
    public PrepCategory category() { return PrepCategory.SUMMARY_TABLE_PURPLE; }

    private PurityContext loadPurplePurity(String sampleId) throws IOException
    {
        String baseDir = mConfig.getPurpleDir(sampleId);
        String purityFile = PurplePurity.generateFilename(baseDir, sampleId);
        String qcFile = PurpleQCFile.generateFilename(baseDir, sampleId);

        return PurityContextFile.readWithQC(qcFile, purityFile);
    }

    @VisibleForTesting
    static EnumMap<PurpleQCStatus, QcStatus> createQcStatusMappings(Set<PurpleQCStatus> purpleQCStatuses, ThresholdRegistry thresholds)
    {
        PurpleQCStatusConverter converter = new PurpleQCStatusConverter(thresholds);

        EnumMap<PurpleQCStatus, QcStatus> qcStatuses = new EnumMap<>(PurpleQCStatus.class);

        for(PurpleQCStatus purpleQCStatus : PurpleQCStatus.values())
        {
            QcStatus qseeQCStatus = converter.toQseeQcStatus(purpleQCStatus);

            QcStatus qcStatus = purpleQCStatuses.contains(purpleQCStatus)
                    ? qseeQCStatus
                    : QcStatus.createPass(qseeQCStatus);

            qcStatuses.put(purpleQCStatus, qcStatus);
        }

        return qcStatuses;
    }

    @VisibleForTesting
    static QcStatus getTincQcStatus(EnumMap<PurpleQCStatus, QcStatus> qcStatusMappings)
    {
        QcStatus maybeFail = qcStatusMappings.get(PurpleQCStatus.FAIL_TINC);
        if(maybeFail.type() != QcStatusType.PASS)
            return maybeFail;

        QcStatus maybeWarn = qcStatusMappings.get(PurpleQCStatus.WARN_TINC);
        if(maybeWarn.type() != QcStatusType.PASS)
            return maybeWarn;

        QcStatus pass = QcStatus.createPass(maybeFail); // Display fail threshold

        return pass;
    }

    @VisibleForTesting
    static List<Feature> createFeatures(PurityContext purityContext, ThresholdRegistry thresholds)
    {
        PurpleQC purpleQC = purityContext.qc();
        FittedPurity purpleFit = purityContext.bestFit();

        EnumMap<PurpleQCStatus, QcStatus> qcStatusMappings = createQcStatusMappings(purityContext.qc().status(), thresholds);

        EnumMap<SummaryTableFeature, Feature> featuresMap = new EnumMap<>(SummaryTableFeature.class);

        putFeature(featuresMap, PLOIDY, purpleFit.ploidy(), QcStatus.createEmpty());
        putFeature(featuresMap, PURITY, purpleFit.purity(), qcStatusMappings.get(PurpleQCStatus.WARN_LOW_PURITY));
        putFeature(featuresMap, LOH_PERCENT, purpleQC.lohPercent(), QcStatus.createEmpty());
        putFeature(featuresMap, UNSUPPORTED_CN_SEGMENTS, purpleQC.unsupportedCopyNumberSegments(), qcStatusMappings.get(PurpleQCStatus.WARN_HIGH_COPY_NUMBER_NOISE));
        putFeature(featuresMap, DELETED_GENES, purpleQC.deletedGenes(), qcStatusMappings.get(PurpleQCStatus.WARN_DELETED_GENES));

        putFeature(featuresMap, TINC, purpleQC.tincLevel(), getTincQcStatus(qcStatusMappings));
        putFeature(featuresMap, CONTAMINATION, purpleQC.contamination(), qcStatusMappings.get(PurpleQCStatus.FAIL_CONTAMINATION));

        putFeature(featuresMap, TMB_SMALL_VARIANTS, purityContext.tumorMutationalBurdenPerMb(), QcStatus.createEmpty());
        putFeature(featuresMap, TMB_MS_INDELS, purityContext.microsatelliteIndelsPerMb(), QcStatus.createEmpty());
        putFeature(featuresMap, TMB_STRUCTURAL_VARIANTS, purityContext.svTumorMutationalBurden() / MB_PER_GENOME, QcStatus.createEmpty());

        return featuresMap.values().stream().toList();
    }

    @Override
    public List<Feature> extractSampleData(String sampleId, @NotNull SampleType sampleType) throws IOException
    {
        if(sampleType != SampleType.TUMOR)
            return List.of();

        PurityContext purityContext = loadPurplePurity(sampleId);
        List<Feature> features = createFeatures(purityContext, mConfig.QcThresholds);
        return features;
    }
}
