package com.hartwig.hmftools.compar.common.field;

import static java.lang.String.format;

import java.util.Objects;

import org.jetbrains.annotations.Nullable;

public class StringFieldValue extends FieldValue
{
    @Nullable
    public final String Value;

    public StringFieldValue(final FieldInfo field, @Nullable final String value)
    {
        super(field);
        Value = value;
    }

    @Override
    public boolean hasDifference(final FieldValue other)
    {
        StringFieldValue otherValue = (StringFieldValue)other;
        return !Objects.equals(Value, otherValue.Value);
    }

    @Override
    public String toString() { return format("%s=%s", name(), Value); }

    @Override
    public String displayValue() { return Objects.requireNonNullElse(Value, ""); }
}
