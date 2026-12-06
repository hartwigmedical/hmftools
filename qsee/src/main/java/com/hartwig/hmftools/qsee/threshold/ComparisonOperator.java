package com.hartwig.hmftools.qsee.threshold;

public enum ComparisonOperator
{
    LESS_THAN("<"),
    LESS_THAN_OR_EQUAL("<="),
    GREATER_THAN_OR_EQUAL(">="),
    GREATER_THAN(">");

    private final String mOperatorString;

    ComparisonOperator(String operatorString)
    {
        mOperatorString = operatorString;
    }

    public String operatorString() { return mOperatorString; }

    public static ComparisonOperator fromString(String string)
    {
        for(ComparisonOperator operator : values())
        {
            if(string.equals(operator.name()) || string.equals(operator.operatorString()))
                return operator;
        }

        throw new IllegalArgumentException("Unknown comparison operator: " + string);
    }
}
