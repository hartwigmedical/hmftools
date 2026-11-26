package com.hartwig.hmftools.tars.liftback.merge;

import com.hartwig.hmftools.tars.liftback.LiftedAlignment;

// One candidate alignment of a supplementary record: its own alignment or one of its XA alternates.
public record RecordAlignment(int recordIndex, int alignmentIndex, LiftedAlignment alignment, int mapQuality)
{
}
