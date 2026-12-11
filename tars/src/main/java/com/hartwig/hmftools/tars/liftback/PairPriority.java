package com.hartwig.hmftools.tars.liftback;

import static java.lang.String.format;

import static com.hartwig.hmftools.common.sv.SvUtils.formSvType;
import static com.hartwig.hmftools.tars.common.TarsConstants.LOCAL_SV_MAX_LENGTH;

import com.hartwig.hmftools.common.genome.region.Orientation;
import com.hartwig.hmftools.common.sv.StructuralVariantType;

// Ranks two alignments of a read pair or split read, best first, see README Steps 2.1 and 3.
//   - LOCAL: mates under 1 kb apart (Step 3 only)
//   - then the shortest DEL, DUP, then INV, up to 1 Mb
//   - OTHER: another chromosome or over 1 Mb
public record PairPriority(
        Category category,
        long length
) implements Comparable<PairPriority>
{
    public static final PairPriority OTHER = new PairPriority(Category.OTHER, Long.MAX_VALUE);

    public static PairPriority of(
            final String firstChromosome, final int firstPosition, final Orientation firstOrientation,
            final String secondChromosome, final int secondPosition, final Orientation secondOrientation, final long separation)
    {
        if(separation > LOCAL_SV_MAX_LENGTH)
        {
            return OTHER;
        }

        StructuralVariantType svType = formSvType(
                firstChromosome, secondChromosome, firstPosition, secondPosition, firstOrientation, secondOrientation, false);

        switch(svType)
        {
            case DEL:
                return new PairPriority(Category.DELETION, separation);
            case DUP:
                return new PairPriority(Category.DUPLICATION, separation);
            case INV:
                return new PairPriority(Category.INVERSION, separation);
            case BND:
                return OTHER;
            default:
                throw new IllegalStateException(format("unexpected SV type(%s)", svType));
        }
    }

    @Override
    public int compareTo(final PairPriority other)
    {
        int categoryComparison = category.compareTo(other.category);
        return categoryComparison != 0 ? categoryComparison : Long.compare(length, other.length);
    }

    public enum Category
    {
        LOCAL,
        DELETION,
        DUPLICATION,
        INVERSION,
        OTHER
    }
}
