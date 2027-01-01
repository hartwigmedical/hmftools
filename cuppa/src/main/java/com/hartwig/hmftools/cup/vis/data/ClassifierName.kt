package com.hartwig.hmftools.cup.vis.data

enum class ClassifierName(val displayName: String)
{
    COMBINED("COMBINED"),
    DNA_COMBINED("DNA COMBINED"),
    GEN_POS("GENOMIC POSITION"),
    SNV96("SNV96"),
    EVENT("EVENT"),
    RNA_COMBINED("RNA COMBINED"),
    GENE_EXP("GENE EXPRESSION"),
    ALT_SJ("ALT SJ");

    companion object
    {
        fun fromString(fileValue: String): ClassifierName = valueOf(fileValue.uppercase())
    }
}
