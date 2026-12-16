package com.hartwig.hmftools.qsee.feature;

import org.jetbrains.annotations.Nullable;

public enum NumberFormat
{
    NONE,

    NUMBER,
    PERCENT,
    LOG10;

    public String displayString()
    {
        return (this == NumberFormat.NONE) ? "" : this.toString();
    }

    public static NumberFormat fromDisplayString(@Nullable String displayString)
    {
        return (displayString == null || displayString.isEmpty()) ? NONE : valueOf(displayString);
    }
}
