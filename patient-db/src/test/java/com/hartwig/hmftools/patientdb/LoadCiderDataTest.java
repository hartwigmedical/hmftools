package com.hartwig.hmftools.patientdb;

import static org.junit.Assert.assertEquals;

import java.util.List;

import com.hartwig.hmftools.common.cider.Cdr3LocusSummary;
import com.hartwig.hmftools.common.cider.Cdr3Sequence;
import com.hartwig.hmftools.patientdb.database.hmfpatients.Tables;
import com.hartwig.hmftools.patientdb.database.hmfpatients.tables.records.Cdr3locussummaryRecord;
import com.hartwig.hmftools.patientdb.database.hmfpatients.tables.records.Cdr3sequenceRecord;

import org.junit.Ignore;
import org.junit.Test;

@Ignore
public class LoadCiderDataTest extends DatabaseTestBase
{
    @Test
    public void canWriteCdr3Sequence()
    {
        Cdr3Sequence sequence = new Cdr3Sequence(
                "CCT", "P", "IGL", "NO_VDJ_ALIGNMENT;MIN_LENGTH", "NO_VDJ_ALIGNMENT", 1, 2, true, false, null, null, null, null);

        databaseAccess.writeCdr3Sequences(TEST_SAMPLE_ID, List.of(sequence));
        List<Cdr3sequenceRecord> records = fetchTable(Tables.CDR3SEQUENCE, Cdr3sequenceRecord.class);
        assertEquals(1, records.size());
    }

    @Test
    public void canWriteCdr3LocusSummary()
    {
        Cdr3LocusSummary summary = new Cdr3LocusSummary("IGH", 18221, 18685, false, 29, 0);

        databaseAccess.writeCdr3LocusSummaries(TEST_SAMPLE_ID, List.of(summary));
        List<Cdr3locussummaryRecord> records = fetchTable(Tables.CDR3LOCUSSUMMARY, Cdr3locussummaryRecord.class);
        assertEquals(1, records.size());
    }
}
