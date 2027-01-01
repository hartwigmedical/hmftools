package com.hartwig.hmftools.cup.prep;

public enum ItemType
{
    SIGNATURE("sig", null),
    SNV96("snv96", null),
    GEN_POS("gen_pos", null),

    TUMOR_MUTATIONAL_BURDEN("event", "tmb"),

    SAMPLE_TRAIT("event", "trait"),
    SV_COUNT("event", "sv"),
    VIRUS("event", "virus"),
    FUSION("event", "fusion"),
    DRIVER("event", "driver"),

    EXPRESSION("gene_exp", null),
    ALT_SJ("alt_sj", null);

    private final String mMainType;
    private final String mSubType;

    ItemType(String mainType, String subType)
    {
        mMainType = mainType;
        mSubType = subType;
    }

    public String getAlias()
    {
        return mSubType == null
                ? mMainType
                : mMainType + "." + mSubType;
    }

    public String getSubType()
    {
        return mSubType;
    }

    public static ItemType fromAlias(String alias)
    {
        for(ItemType itemType : values())
        {
            if(itemType.getAlias().equals(alias))
                return itemType;
        }

        throw new IllegalArgumentException("Invalid alias: " + alias);
    }
}
