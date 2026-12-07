package com.hartwig.hmftools.qsee.threshold;

public enum ComparisonOperator
{
    LESS_THAN("<", Direction.LESS),
    LESS_THAN_OR_EQUAL("<=", Direction.LESS),
    GREATER_THAN_OR_EQUAL(">=", Direction.GREATER),
    GREATER_THAN(">", Direction.GREATER);

    public enum Direction { LESS, GREATER }

    private final String mOperatorString;
    private final Direction mDirection;

    ComparisonOperator(String operatorString, Direction direction)
    {
        mOperatorString = operatorString;
        mDirection = direction;
    }

    public String operatorString() { return mOperatorString; }

    public Direction direction() { return mDirection; }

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
