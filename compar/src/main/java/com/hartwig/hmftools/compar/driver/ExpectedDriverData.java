package com.hartwig.hmftools.compar.driver;

import static com.hartwig.hmftools.compar.common.CategoryType.DRIVER;

import java.util.Arrays;
import java.util.Comparator;
import java.util.EnumSet;
import java.util.Set;

import com.hartwig.hmftools.common.driver.DriverType;
import com.hartwig.hmftools.compar.ComparableItem;
import com.hartwig.hmftools.compar.common.CategoryType;

// a driver from expected findings, keyed DriverType_Gene as Compar writes driver keys, where HOM_DISRUPTION stands for
// either homozygous disruption type, since orthogonal methods such as IHC cannot tell a deletion from a duplication
public class ExpectedDriverData extends ComparableItem
{
    public static final String HOM_DISRUPTION = "HOM_DISRUPTION";

    private final String mKey;
    private final String mGene;
    private final Set<DriverType> mDriverTypes;

    private ExpectedDriverData(final String key, final String gene, final Set<DriverType> driverTypes)
    {
        mKey = key;
        mGene = gene;
        mDriverTypes = driverTypes;
    }

    public static ExpectedDriverData fromKey(final String key)
    {
        if(key.startsWith(HOM_DISRUPTION + "_") && key.length() > HOM_DISRUPTION.length() + 1)
        {
            return new ExpectedDriverData(
                    key, key.substring(HOM_DISRUPTION.length() + 1),
                    EnumSet.of(DriverType.HOM_DEL_DISRUPTION, DriverType.HOM_DUP_DISRUPTION));
        }

        DriverType driverType = Arrays.stream(DriverType.values())
                .filter(x -> key.startsWith(x + "_") && key.length() > x.toString().length() + 1)
                .max(Comparator.comparingInt(x -> x.toString().length()))
                .orElseThrow(() -> new IllegalArgumentException("expected driver key(" + key + ") is not DriverType_Gene"));

        return new ExpectedDriverData(key, key.substring(driverType.toString().length() + 1), EnumSet.of(driverType));
    }

    @Override
    public CategoryType category() { return DRIVER; }

    @Override
    public String key() { return mKey; }

    @Override
    public String geneName() { return mGene; }

    @Override
    public boolean matches(final ComparableItem other)
    {
        if(!(other instanceof DriverData otherDriver))
            return false;

        return otherDriver.DriverCatalog.gene().equals(mGene) && mDriverTypes.contains(otherDriver.DriverCatalog.driver());
    }
}
