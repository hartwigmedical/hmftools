package com.hartwig.hmftools.qsee.threshold;

import static com.hartwig.hmftools.qsee.feature.category.table.SummaryTableFeature.MEAN_COVERAGE;

import static org.junit.Assert.assertNotNull;

import java.util.List;

import com.hartwig.hmftools.common.sequencing.SequencingType;
import com.hartwig.hmftools.qsee.common.SampleType;
import com.hartwig.hmftools.qsee.status.QcStatusType;

import org.junit.Test;

public class ThresholdsFileTest
{
    @Test
    public void defaultThresholdsValidForAllConfigs()
    {
        for(SequencingType sequencingType : SequencingType.values())
        {
            for(boolean targetedMode : List.of(false, true))
            {
                String column = ThresholdsFile.thresholdValueColumn(sequencingType, targetedMode);
                ThresholdRegistry registry = new ThresholdRegistry(ThresholdsFile.readDefault(column));
                assertNotNull(registry.getThreshold(MEAN_COVERAGE, SampleType.TUMOR, QcStatusType.WARN));
            }
        }
    }
}
