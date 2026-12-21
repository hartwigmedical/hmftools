package com.hartwig.hmftools.patientdb;

import static org.junit.Assert.assertEquals;

import java.util.List;

import com.hartwig.hmftools.common.viridian.ClonalityStatus;
import com.hartwig.hmftools.common.viridian.ReportQcStatus;
import com.hartwig.hmftools.common.viridian.VirusReport;
import com.hartwig.hmftools.common.virus.VirusType;
import com.hartwig.hmftools.patientdb.database.hmfpatients.Tables;
import com.hartwig.hmftools.patientdb.database.hmfpatients.tables.records.VirusreportRecord;

import org.junit.Ignore;
import org.junit.Test;

@Ignore
public class LoadViridianDataTest extends DatabaseTestBase
{
    @Test
    public void canWriteVirusReports()
    {
        // The second report has the nullable fields set to null.
        List<VirusReport> reports = List.of(
                new VirusReport("Human papillomavirus type 16", "Human papillomavirus", ReportQcStatus.AMBIGUOUS_VIRUS,
                        VirusType.HPV, 3, 0.9161, 19.7927, 2.639, ClonalityStatus.CLONAL, true),
                new VirusReport("JC polyomavirus", "JC polyomavirus", ReportQcStatus.NO_ABNORMALITIES,
                        null, 0, 0.8355, 14.8793, null, ClonalityStatus.PURPLE_FAIL_NO_TUMOR, false));

        databaseAccess.writeVirusReports(TEST_SAMPLE_ID, reports);

        List<VirusReport> loaded = fetchTable(Tables.VIRUSREPORT, VirusreportRecord.class).stream()
                .map(LoadViridianDataTest::toVirusReport)
                .toList();
        assertEquals(reports, loaded);
    }

    private static VirusReport toVirusReport(final VirusreportRecord record)
    {
        String interpretation = record.getInterpretation();
        return new VirusReport(
                record.getVirusname(),
                record.getVirusgroup(),
                ReportQcStatus.valueOf(record.getQcstatus()),
                interpretation != null ? VirusType.fromVirusName(interpretation) : null,
                record.getIntegrations(),
                record.getPercentagecovered(),
                record.getMeancoverage(),
                record.getCopiespertumorcell(),
                ClonalityStatus.valueOf(record.getClonalitystatus()),
                record.getReported() == 1);
    }
}
