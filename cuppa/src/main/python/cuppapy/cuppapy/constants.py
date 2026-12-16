from __future__ import annotations


## Classifier ================================
class SUB_CLF_NAMES:
    GEN_POS = "gen_pos"
    SNV96 = "snv96"
    EVENT = "event"

    GENE_EXP = "gene_exp"
    ALT_SJ = "alt_sj"

    @classmethod
    def get_dna_clf_names(cls) -> list[str]:
        return [cls.GEN_POS, cls.SNV96, cls.EVENT]

    @classmethod
    def get_rna_clf_names(cls) -> list[str]:
        return [cls.GENE_EXP, cls.ALT_SJ]
