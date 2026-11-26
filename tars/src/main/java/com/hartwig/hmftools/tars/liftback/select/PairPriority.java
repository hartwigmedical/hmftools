package com.hartwig.hmftools.tars.liftback.select;

import static com.hartwig.hmftools.tars.common.TarsConstants.LOCAL_SV_MAX_LENGTH;

import com.hartwig.hmftools.common.genome.region.Orientation;

// How two alignments of a read or read pair relate on one chromosome: local first, then the shortest DEL, DUP or INV.
public record PairPriority(Category category, long length) implements Comparable<PairPriority>
{
    public static final PairPriority OTHER = new PairPriority(Category.OTHER, Long.MAX_VALUE);

    public static PairPriority of(
            final int firstPosition, final Orientation firstOrientation,
            final int secondPosition, final Orientation secondOrientation, final long separation)
    {
        if(separation > LOCAL_SV_MAX_LENGTH)
        {
            return OTHER;
        }
        if(firstOrientation == secondOrientation)
        {
            return new PairPriority(Category.INVERSION, separation);
        }
        if(firstPosition == secondPosition)
        {
            return new PairPriority(Category.DUPLICATION, separation);
        }

        boolean firstIsLower = firstPosition < secondPosition;
        Category category = firstIsLower == firstOrientation.isForward() ? Category.DELETION : Category.DUPLICATION;
        return new PairPriority(category, separation);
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
