package com.hartwig.hmftools.qsee.status;

import org.jetbrains.annotations.Nullable;

public enum QcStatusType
{
    NONE,

    PASS,
    WARN,
    FAIL;

    public String displayString()
    {
        return this == QcStatusType.NONE ? "" : this.toString();
    }

    public static QcStatusType fromDisplayString(@Nullable String displayString)
    {
        return (displayString == null || displayString.isEmpty()) ? NONE : valueOf(displayString);
    }
}
