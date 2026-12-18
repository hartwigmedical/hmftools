from __future__ import annotations

from importlib import resources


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


## Sex-specific classes ================================
DEFAULT_KEYWORDS_MALE_CLASSES = ("prostate","penis","penile","testis","testicular")
DEFAULT_KEYWORDS_FEMALE_CLASSES = ("ovary","fallopian","ovarian","uterus","uterine","endometrium","endometrial","cervix","cervical")


## Overrides ================================
## Copied from pycuppa's resources/feature_overrides/ (same file pycuppa uses by default)
DEFAULT_FUSION_OVERRIDES_PATH = str(
    resources.files("cuppapy") / "resources" / "20230731-fusion_overrides.split_adenoid_salivary.txt"
)
SEX_FEATURE_NAME = "event.trait.is_male"
FUSION_FEATURE_PATTERN = "^event[.]fusion[.]"
