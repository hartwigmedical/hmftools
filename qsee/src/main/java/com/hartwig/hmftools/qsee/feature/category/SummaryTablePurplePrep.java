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
import static com.hartwig.hmftools.qsee.threshold.ComparisonOperator.GREATER_THAN;
import static com.hartwig.hmftools.qsee.threshold.ComparisonOperator.GREATER_THAN_OR_EQUAL;
import static com.hartwig.hmftools.qsee.threshold.ComparisonOperator.LESS_THAN;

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
import com.hartwig.hmftools.qsee.status.QcStatus;
import com.hartwig.hmftools.qsee.status.QcStatusType;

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

    private static QcStatus convertPurpleQcStatus(PurpleQCStatus purpleQCStatus)
    {
        return switch(purpleQCStatus)
        {
            case PASS -> QcStatus.createEmpty();
            case WARN_DELETED_GENES -> new QcStatus(QcStatusType.WARN, GREATER_THAN, PurpleQCStatus.MAX_DELETED_GENES);
            case WARN_HIGH_COPY_NUMBER_NOISE -> new QcStatus(QcStatusType.WARN, GREATER_THAN, PurpleQCStatus.MAX_UNSUPPORTED_SEGMENTS);
            case WARN_LOW_PURITY -> new QcStatus(QcStatusType.WARN, LESS_THAN, PurpleQCStatus.MIN_PURITY);
            case WARN_TINC -> new QcStatus(QcStatusType.WARN, GREATER_THAN, PurpleQCStatus.TINC_WARN_LEVEL);
            case FAIL_TINC -> new QcStatus(QcStatusType.FAIL, GREATER_THAN_OR_EQUAL, PurpleQCStatus.TINC_FAIL_LEVEL);
            case WARN_CONTAMINATION -> new QcStatus(QcStatusType.WARN, GREATER_THAN_OR_EQUAL, PurpleQCStatus.CONTAMINATION_WARN_LEVEL);
            case FAIL_CONTAMINATION -> new QcStatus(QcStatusType.FAIL, GREATER_THAN_OR_EQUAL, PurpleQCStatus.CONTAMINATION_FAIL_LEVEL);
            case FAIL_NO_TUMOR -> QcStatus.createWithoutThreshold(QcStatusType.FAIL);
            case WARN_GENDER_MISMATCH -> QcStatus.createWithoutThreshold(QcStatusType.WARN);

            default -> throw new IllegalArgumentException("QC threshold not defined for PurpleQCStatus(" + purpleQCStatus + ")");
        };
    }

    @VisibleForTesting
    static EnumMap<PurpleQCStatus, QcStatus> createQcStatusMappings(Set<PurpleQCStatus> purpleQCStatuses)
    {
        EnumMap<PurpleQCStatus, QcStatus> qcStatuses = new EnumMap<>(PurpleQCStatus.class);

        for(PurpleQCStatus purpleQCStatus : PurpleQCStatus.values())
        {
            QcStatus qseeQCStatus = convertPurpleQcStatus(purpleQCStatus);

            QcStatus qcStatus = purpleQCStatuses.contains(purpleQCStatus)
                    ? qseeQCStatus
                    : QcStatus.createPass(qseeQCStatus);

            qcStatuses.put(purpleQCStatus, qcStatus);
        }

        return qcStatuses;
    }

    @VisibleForTesting
    static QcStatus getFailOrWarnQcStatus(
            EnumMap<PurpleQCStatus, QcStatus> qcStatusMappings,
            PurpleQCStatus failStatus,
            PurpleQCStatus warnStatus
    ){
        QcStatus maybeFail = qcStatusMappings.get(failStatus);
        if(maybeFail.type() != QcStatusType.PASS)
            return maybeFail;

        QcStatus maybeWarn = qcStatusMappings.get(warnStatus);
        if(maybeWarn.type() != QcStatusType.PASS)
            return maybeWarn;

        QcStatus pass = QcStatus.createPass(maybeFail); // PASS shows the fail threshold value

        return pass;
    }

    @VisibleForTesting
    static List<Feature> createFeatures(PurityContext purityContext)
    {
        PurpleQC purpleQC = purityContext.qc();
        FittedPurity purpleFit = purityContext.bestFit();

        EnumMap<PurpleQCStatus, QcStatus> qcStatusMappings = createQcStatusMappings(purityContext.qc().status());

        EnumMap<SummaryTableFeature, Feature> featuresMap = new EnumMap<>(SummaryTableFeature.class);

        putFeature(featuresMap, PLOIDY, purpleFit.ploidy(), QcStatus.createEmpty());
        putFeature(featuresMap, PURITY, purpleFit.purity(), qcStatusMappings.get(PurpleQCStatus.WARN_LOW_PURITY));
        putFeature(featuresMap, LOH_PERCENT, purpleQC.lohPercent(), QcStatus.createEmpty());
        putFeature(featuresMap, UNSUPPORTED_CN_SEGMENTS, purpleQC.unsupportedCopyNumberSegments(), qcStatusMappings.get(PurpleQCStatus.WARN_HIGH_COPY_NUMBER_NOISE));
        putFeature(featuresMap, DELETED_GENES, purpleQC.deletedGenes(), qcStatusMappings.get(PurpleQCStatus.WARN_DELETED_GENES));

        putFeature(featuresMap, TINC, purpleQC.tincLevel(), getFailOrWarnQcStatus(qcStatusMappings, PurpleQCStatus.FAIL_TINC, PurpleQCStatus.WARN_TINC));
        putFeature(featuresMap, CONTAMINATION, purpleQC.contamination(), getFailOrWarnQcStatus(qcStatusMappings, PurpleQCStatus.FAIL_CONTAMINATION, PurpleQCStatus.WARN_CONTAMINATION));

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
        List<Feature> features = createFeatures(purityContext);
        return features;
    }
}
