package com.hartwig.hmftools.qsee.threshold;

import static com.hartwig.hmftools.qsee.common.QseeConstants.QC_LOGGER;
import static com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_FEATURE_NAME;
import static com.hartwig.hmftools.qsee.common.QseeFileCommon.COL_SAMPLE_TYPE;

import java.io.BufferedReader;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.util.ArrayList;
import java.util.List;

import com.hartwig.hmftools.common.sequencing.SequencingType;
import com.hartwig.hmftools.common.utils.file.DelimFileReader;
import com.hartwig.hmftools.qsee.common.SampleType;
import com.hartwig.hmftools.qsee.status.QcStatusType;

public class ThresholdsFile
{
    public static final String THRESHOLDS_FILE_CFG = "thresholds_file";
    public static final String THRESHOLDS_FILE_CFG_DESC = "Path to thresholds file, replacing the bundled default thresholds";

    public static final String DEFAULT_THRESHOLDS_RESOURCE = "/thresholds/qsee.default_thresholds.tsv";

    public static final String COL_QC_STATUS_TYPE = "QcStatusType";
    public static final String COL_COMPARISON_OPERATOR = "ComparisonOperator";
    public static final String COL_THRESHOLD_VALUE = "ThresholdValue";

    public static String thresholdValueColumn(SequencingType sequencingType, boolean targetedMode)
    {
        return sequencingType.name() + "_" + (targetedMode ? "TARGETED" : "WGS");
    }

    public static ThresholdRegistry read(String filename)
    {
        QC_LOGGER.info("Reading thresholds from file: {}", filename);

        try(DelimFileReader reader = new DelimFileReader(filename))
        {
            return read(reader, COL_THRESHOLD_VALUE);
        }
    }

    public static ThresholdRegistry readDefault(String thresholdValueColumn)
    {
        QC_LOGGER.info("Reading default thresholds({}) from resource: {}", thresholdValueColumn, DEFAULT_THRESHOLDS_RESOURCE);

        InputStream inputStream = ThresholdsFile.class.getResourceAsStream(DEFAULT_THRESHOLDS_RESOURCE);
        try(DelimFileReader reader = new DelimFileReader(new BufferedReader(new InputStreamReader(inputStream))))
        {
            return read(reader, thresholdValueColumn);
        }
    }

    private static ThresholdRegistry read(DelimFileReader reader, String thresholdValueColumn)
    {
        List<QcThreshold> thresholds = new ArrayList<>();

        for(DelimFileReader.Row row : reader)
        {
            String featureName = row.get(COL_FEATURE_NAME);
            SampleType sampleType = SampleType.valueOf(row.get(COL_SAMPLE_TYPE));
            QcStatusType qcStatusType = QcStatusType.valueOf(row.get(COL_QC_STATUS_TYPE));
            ComparisonOperator operator = ComparisonOperator.fromString(row.get(COL_COMPARISON_OPERATOR));
            double thresholdValue = row.getDouble(thresholdValueColumn);

            thresholds.add(new QcThreshold(featureName, sampleType, qcStatusType, operator, thresholdValue));
        }

        return new ThresholdRegistry(thresholds);
    }
}
