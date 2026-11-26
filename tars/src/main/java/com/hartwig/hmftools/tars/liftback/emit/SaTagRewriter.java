package com.hartwig.hmftools.tars.liftback.emit;

import java.util.ArrayList;
import java.util.List;

import com.hartwig.hmftools.common.bam.SupplementaryReadData;

import htsjdk.samtools.SAMRecord;

public final class SaTagRewriter
{
    static String buildForRecord(final List<SAMRecord> records, final boolean[] willEmit, final int recordIndex)
    {
        List<SupplementaryReadData> alignments = new ArrayList<>();

        for(int i = 0; i < records.size(); ++i)
        {
            if(i == recordIndex || !willEmit[i])
            {
                continue;
            }

            alignments.add(SupplementaryReadData.createSupplementaryReadDataForRecord(records.get(i)));
        }

        return alignments.isEmpty() ? null : SupplementaryReadData.alignmentsToSamTag(alignments);
    }
}
