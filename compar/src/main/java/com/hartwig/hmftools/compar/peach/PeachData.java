package com.hartwig.hmftools.compar.peach;

import static com.hartwig.hmftools.compar.common.CategoryType.PEACH;

import java.util.List;

import com.hartwig.hmftools.common.peach.ImmutablePeachGenotype;
import com.hartwig.hmftools.common.peach.PeachGenotype;
import com.hartwig.hmftools.compar.ComparableItem;
import com.hartwig.hmftools.compar.common.CategoryType;
import com.hartwig.hmftools.compar.common.ExpectedValue;
import com.hartwig.hmftools.compar.common.field.FieldInfo;

public class PeachData extends ComparableItem
{
    public final PeachGenotype Genotype;

    public PeachData(final PeachGenotype genotype, final List<FieldInfo> fields)
    {
        Genotype = genotype;

        addIntValue(PeachComparer.Fields.AlleleCount.toString(), genotype.alleleCount(), fields);
        addStringValue(PeachComparer.Fields.Function.toString(), genotype.function(), fields);
        addStringValue(PeachComparer.Fields.Drugs.toString(), genotype.linkedDrugs(), fields);
        addStringValue(PeachComparer.Fields.PrescriptionUrls.toString(), genotype.urlPrescriptionInfo(), fields);
    }

    private PeachData(final PeachGenotype genotype)
    {
        Genotype = genotype;
    }

    public static PeachData fromExpected(final List<ExpectedValue> expectedValues, final List<FieldInfo> fields)
    {
        String key = expectedValues.get(0).Key;
        String[] keyParts = key.split(" ", 2);

        if(keyParts.length != 2 || keyParts[0].isEmpty() || keyParts[1].isEmpty() || !keyParts[1].equals(keyParts[1].trim()))
            throw new IllegalArgumentException("expected PEACH key(" + key + ") is not Gene Haplotype");

        int alleleCount = 0;
        String function = "";
        String linkedDrugs = "";
        String prescriptionUrls = "";

        for(ExpectedValue expectedValue : expectedValues)
        {
            if(expectedValue.FieldName.equals(PeachComparer.Fields.AlleleCount.toString()))
                alleleCount = Integer.parseInt(expectedValue.Value);
            else if(expectedValue.FieldName.equals(PeachComparer.Fields.Function.toString()))
                function = expectedValue.Value;
            else if(expectedValue.FieldName.equals(PeachComparer.Fields.Drugs.toString()))
                linkedDrugs = expectedValue.Value;
            else if(expectedValue.FieldName.equals(PeachComparer.Fields.PrescriptionUrls.toString()))
                prescriptionUrls = expectedValue.Value;
        }

        PeachGenotype genotype = ImmutablePeachGenotype.builder()
                .gene(keyParts[0])
                .allele(keyParts[1])
                .alleleCount(alleleCount)
                .function(function)
                .linkedDrugs(linkedDrugs)
                .urlPrescriptionInfo(prescriptionUrls)
                .build();

        PeachData peachData = new PeachData(genotype);
        peachData.addExpectedValues(expectedValues, fields);
        return peachData;
    }

    private void addExpectedValues(final List<ExpectedValue> expectedValues, final List<FieldInfo> fields)
    {
        for(ExpectedValue expectedValue : expectedValues)
        {
            if(expectedValue.FieldName.equals(PeachComparer.Fields.AlleleCount.toString()))
                addIntValue(PeachComparer.Fields.AlleleCount.toString(), Genotype.alleleCount(), fields);
            else if(expectedValue.FieldName.equals(PeachComparer.Fields.Function.toString()))
                addStringValue(PeachComparer.Fields.Function.toString(), Genotype.function(), fields);
            else if(expectedValue.FieldName.equals(PeachComparer.Fields.Drugs.toString()))
                addStringValue(PeachComparer.Fields.Drugs.toString(), Genotype.linkedDrugs(), fields);
            else if(expectedValue.FieldName.equals(PeachComparer.Fields.PrescriptionUrls.toString()))
                addStringValue(PeachComparer.Fields.PrescriptionUrls.toString(), Genotype.urlPrescriptionInfo(), fields);
        }
    }

    @Override
    public CategoryType category()
    {
        return PEACH;
    }

    @Override
    public String key()
    {
        return Genotype.gene() + " " + Genotype.allele();
    }

    @Override
    public boolean matches(final ComparableItem other)
    {
        final PeachData otherData = (PeachData) other;
        if(!Genotype.gene().equals(otherData.Genotype.gene()))
        {
            return false;
        }
        return Genotype.allele().equals(otherData.Genotype.allele());
    }
}
