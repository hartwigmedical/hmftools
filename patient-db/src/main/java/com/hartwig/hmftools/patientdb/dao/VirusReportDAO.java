package com.hartwig.hmftools.patientdb.dao;

import static com.hartwig.hmftools.patientdb.dao.DatabaseUtil.DB_BATCH_INSERT_SIZE;
import static com.hartwig.hmftools.patientdb.database.hmfpatients.Tables.VIRUSREPORT;

import java.sql.Timestamp;
import java.util.Date;
import java.util.List;

import com.google.common.collect.Iterables;
import com.hartwig.hmftools.common.viridian.VirusReport;
import com.hartwig.hmftools.common.virus.VirusType;

import org.jooq.DSLContext;
import org.jooq.InsertValuesStep12;

class VirusReportDAO
{
    private final DSLContext context;

    VirusReportDAO(final DSLContext context)
    {
        this.context = context;
    }

    void writeVirusReports(final String sample, final List<VirusReport> virusReports)
    {
        deleteVirusReportsForSample(sample);
        Timestamp timestamp = new Timestamp(new Date().getTime());

        for(List<VirusReport> batch : Iterables.partition(virusReports, DB_BATCH_INSERT_SIZE))
        {
            InsertValuesStep12 inserter = context.insertInto(VIRUSREPORT,
                    VIRUSREPORT.MODIFIED,
                    VIRUSREPORT.SAMPLEID,
                    VIRUSREPORT.VIRUSNAME,
                    VIRUSREPORT.VIRUSGROUP,
                    VIRUSREPORT.QCSTATUS,
                    VIRUSREPORT.INTEGRATIONS,
                    VIRUSREPORT.INTERPRETATION,
                    VIRUSREPORT.PERCENTAGECOVERED,
                    VIRUSREPORT.MEANCOVERAGE,
                    VIRUSREPORT.COPIESPERTUMORCELL,
                    VIRUSREPORT.CLONALITYSTATUS,
                    VIRUSREPORT.REPORTED);
            batch.forEach(x -> addVirusReport(timestamp, inserter, sample, x));
            inserter.execute();
        }
    }

    private static void addVirusReport(final Timestamp timestamp, final InsertValuesStep12 inserter, final String sample,
            final VirusReport virusReport)
    {
        VirusType reportingType = virusReport.reportingType();
        inserter.values(timestamp,
                sample,
                virusReport.virusName(),
                virusReport.virusGroup(),
                virusReport.qcStatus().name(),
                virusReport.integrations(),
                reportingType == null ? null : reportingType.toString(),
                virusReport.coveragePercentage(),
                virusReport.meanDepth(),
                virusReport.copiesPerTumorCell(),
                virusReport.clonalityStatus().name(),
                virusReport.isReported());
    }

    void deleteVirusReportsForSample(final String sample)
    {
        context.delete(VIRUSREPORT).where(VIRUSREPORT.SAMPLEID.eq(sample)).execute();
    }
}
