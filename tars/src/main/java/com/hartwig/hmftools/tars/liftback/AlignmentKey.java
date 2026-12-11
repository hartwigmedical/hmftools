package com.hartwig.hmftools.tars.liftback;

// A placement's position, CIGAR and strand, used to drop duplicate placements.
public record AlignmentKey(String chromosome, int position, String cigar, boolean forwardStrand)
{
    public static AlignmentKey from(final LiftedAlignment alignment)
    {
        return new AlignmentKey(
                alignment.liftedPosition().Chromosome, alignment.liftedPosition().Position, alignment.liftedCigar(),
                alignment.forwardStrand());
    }
}
