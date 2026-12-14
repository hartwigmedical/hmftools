package com.hartwig.hmftools.compar.purple;

import static com.hartwig.hmftools.common.genome.refgenome.RefGenomeFunctions.stripChrPrefix;
import static com.hartwig.hmftools.compar.common.CategoryType.COPY_NUMBER;

import java.util.List;

import com.hartwig.hmftools.compar.ComparableItem;
import com.hartwig.hmftools.compar.common.CategoryType;
import com.hartwig.hmftools.compar.common.ExpectedValue;
import com.hartwig.hmftools.compar.common.field.FieldInfo;

// a copy number from expected findings at a position, such as a FISH probe's locus, compared with the pipeline segment
// covering that position
public class ExpectedCopyNumberData extends ComparableItem
{
    private final String mKey;
    private final String mChromosome;
    private final int mPosition;

    private ExpectedCopyNumberData(final String key, final String chromosome, final int position)
    {
        mKey = key;
        mChromosome = chromosome;
        mPosition = position;
    }

    public static ExpectedCopyNumberData fromExpected(final List<ExpectedValue> expectedValues, final List<FieldInfo> fields)
    {
        String key = expectedValues.get(0).Key;
        String[] keyParts = key.split(":");

        if(keyParts.length != 2 || keyParts[0].isEmpty())
            throw new IllegalArgumentException("expected copy number key(" + key + ") is not Chromosome:Position");

        ExpectedCopyNumberData copyNumber = new ExpectedCopyNumberData(key, keyParts[0], Integer.parseInt(keyParts[1]));

        for(ExpectedValue expectedValue : expectedValues)
        {
            String field = expectedValue.FieldName;

            if(field.equals(CopyNumberComparer.Fields.CopyNumber.toString())
            || field.equals(CopyNumberComparer.Fields.MajorAlleleCopyNumber.toString()))
            {
                copyNumber.addDoubleValue(field, Double.parseDouble(expectedValue.Value), fields);
            }
            else if(field.equals(CopyNumberComparer.Fields.Method.toString()))
            {
                copyNumber.addStringValue(field, expectedValue.Value, fields);
            }
        }

        return copyNumber;
    }

    @Override
    public CategoryType category() { return COPY_NUMBER; }

    @Override
    public String key() { return mKey; }

    @Override
    public boolean matches(final ComparableItem other)
    {
        if(!(other instanceof CopyNumberData otherCopyNumber))
            return false;

        return stripChrPrefix(otherCopyNumber.Chromosome).equals(stripChrPrefix(mChromosome))
                && otherCopyNumber.PositionStart <= mPosition && mPosition <= otherCopyNumber.PositionEnd;
    }
}
