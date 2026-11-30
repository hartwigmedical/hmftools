package com.hartwig.hmftools.tars.liftback.translate;

import static com.hartwig.hmftools.common.test.GeneTestUtils.CHR_1;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.bases;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.primaryRecord;
import static com.hartwig.hmftools.tars.liftback.TarsTestFixtures.threeExonContig;

import static org.junit.Assert.assertEquals;

import java.util.List;

import com.hartwig.hmftools.tars.liftback.LiftedRecord;
import com.hartwig.hmftools.tars.liftback.TarsTestFixtures.TestGenome;
import com.hartwig.hmftools.tars.liftback.overhang.OverhangGate;

import org.junit.Test;

import htsjdk.samtools.SAMRecord;

public class LiftedRecordBuilderTest
{
    @Test
    public void testXaAlternateThatLosesAllJunctionsIsDropped()
    {
        SAMRecord record = primaryRecord(CHR_1, 100, "32M");
        record.setReadBases(bases("C".repeat(32)));
        record.setAttribute("XA", CHR_1 + ",+300,20M100N8M4S,0;");

        LiftedRecord lifted = new LiftedRecordBuilder(List.of(threeExonContig()))
                .build(record, new OverhangGate(new TestGenome().with(CHR_1, 5000, 'A').asRefGenome()));

        assertEquals(1, lifted.liftedAlignments().size());
        assertEquals("32M", lifted.primaryAlignment().liftedCigar());
    }
}
