"""
Explicit sub-classifier classes

Each class replaces one of the Pipeline-based sub-classifiers built by pycuppa's
`cuppa.classifier.classifiers.SubClassifiers`. The components and the default logistic regression are the same as in
pycuppa, and they are applied in the same order, so the output is the same. What changes is the structure:

- Each class selects its own feature columns (`select_features()`), which pycuppa's sub-classifier layer did with a
  ColumnTransformer.
- Components are created in `fit()` and stored as fitted attributes (names ending in `_`), instead of as Pipeline steps.
- The final model is a constructor parameter (`model`). Left as None, it is the same logistic regression as in pycuppa.
  Any classifier with `fit()`, `predict_proba()` and `classes_` can be passed instead, such as a random forest.

The classes follow scikit-learn's estimator conventions: `__init__` only stores its parameters. So `sklearn.base.clone()`
and the functions built on it, such as `cross_val_predict()`, work on them.

As in pycuppa, the RNA sub-classifiers drop samples without RNA data: in `fit()` they are left out of training, and
`predict_proba()` returns no row for them.
"""

from __future__ import annotations

from typing import Any, ClassVar

import pandas as pd
from sklearn.base import BaseEstimator, ClassifierMixin, clone
from sklearn.utils.validation import check_is_fitted

from cuppapy.components.feature_selection import Chi2FeatureSelector, MaxScaledChi2FeatureSelector
from cuppapy.components.logistic_regression import LogisticRegression
from cuppapy.components.preprocessing import Log1pTransformer, MaxScaler, NaRowFilter
from cuppapy.components.profile_similarity import NoiseProfileAdder, NonBestSimilarityScaler, ProfileSimilarityTransformer
from cuppapy.constants import SUB_CLF_NAMES
from cuppapy.logger import LoggerMixin


def select_columns(X: pd.DataFrame, pattern: str) -> pd.DataFrame:
    """
    Columns whose name contains a match for the regex `pattern`, in their original order. Selects the same columns as
    sklearn's `make_column_selector(pattern=pattern)`, which pycuppa uses.
    """
    return X.loc[:, X.columns.str.contains(pattern, regex=True)]


def dna_logistic_regression() -> LogisticRegression:
    return LogisticRegression(
        random_state=0, multi_class="multinomial", class_weight="balanced", solver="saga",
        max_iter=1000, penalty="l1", C=1
    )


def rna_logistic_regression() -> LogisticRegression:
    return LogisticRegression(
        random_state=0, multi_class="multinomial", class_weight="balanced", solver="saga",
        max_iter=10000, penalty="l1", C=4
    )


class SubClassifier(ClassifierMixin, BaseEstimator, LoggerMixin):
    """
    Base class for the sub-classifiers

    A subclass sets `name` (the feature prefix, e.g. 'gen_pos') and implements:
    - `_default_model()`: the model used when `model` is None
    - `_fit_features(X, y)`: fits the components on the selected features and returns the transformed training data.
      It returns `y` too, because a component may drop rows.
    - `_transform_features(X)`: applies the fitted components to the selected features
    """

    name: ClassVar[str]

    model: Any

    @classmethod
    def feature_pattern(cls) -> str:
        return f"^{cls.name}"

    def select_features(self, X: pd.DataFrame) -> pd.DataFrame:
        return select_columns(X, self.feature_pattern())

    def _default_model(self) -> Any:
        raise NotImplementedError

    def _fit_features(self, X: pd.DataFrame, y: pd.Series) -> tuple[pd.DataFrame, pd.Series]:
        raise NotImplementedError

    def _transform_features(self, X: pd.DataFrame) -> pd.DataFrame:
        raise NotImplementedError

    def fit_features(self, X: pd.DataFrame, y: pd.Series) -> tuple[pd.DataFrame, pd.Series]:
        """
        Fits the components (everything before the model) on this sub-classifier's columns and returns the transformed
        training data. `fit()` trains the model on this output. Models that take the features instead of the
        probabilities, such as `CuppaRandomForest`, call it directly.

        Returns
        -------
        (X_trans, y_trans)
            `y` is returned too, because the RNA sub-classifiers drop samples without RNA data.
        """
        return self._fit_features(self.select_features(X), y)

    def transform_features(self, X: pd.DataFrame) -> pd.DataFrame:
        """
        Applies the fitted components to this sub-classifier's columns: the model's input at prediction time. The RNA
        sub-classifiers return no row for samples without RNA data.
        """
        check_is_fitted(self)
        return self._transform_features(self.select_features(X))

    def fit(self, X: pd.DataFrame, y: pd.Series) -> "SubClassifier":
        """
        Parameters
        ----------
        X: pandas DataFrame of shape (n_samples, n_features)
            Features of all sub-classifiers. Only the columns starting with `name` are used.

        y: pandas Series of shape (n_samples,)
            Class label per sample

        Returns
        -------
        self
        """
        X_trans, y_trans = self.fit_features(X, y)

        self.model_ = self._default_model() if self.model is None else clone(self.model)
        self.model_.fit(X_trans, y_trans)
        self.classes_ = self.model_.classes_

        return self

    def predict_proba(self, X: pd.DataFrame) -> pd.DataFrame:
        """
        Returns
        -------
        pandas DataFrame of shape (n_samples, n_classes)
            Probability per sample (row) and class (column). RNA sub-classifiers return no row for samples without RNA
            data.
        """
        check_is_fitted(self, "model_")

        X_trans = self.transform_features(X)
        probs = self.model_.predict_proba(X_trans)

        ## pycuppa's LogisticRegression already returns a DataFrame. Other models return a numpy array
        if not isinstance(probs, pd.DataFrame):
            probs = pd.DataFrame(probs, index=X_trans.index, columns=self.model_.classes_)

        return probs

    def predict(self, X: pd.DataFrame) -> pd.Series:
        """Class with the highest probability, per sample"""
        return self.predict_proba(X).idxmax(axis=1)

    def transform(self, X: pd.DataFrame, y: Any = None) -> pd.DataFrame:
        """Same as `predict_proba()`. `y` is not used. Kept for the meta-classifier layer, which takes probabilities"""
        return self.predict_proba(X)

    def fit_transform(self, X: pd.DataFrame, y: pd.Series) -> pd.DataFrame:
        """Probabilities for the training samples, from the model fitted on those same samples (in-sample)"""
        return self.fit(X, y).transform(X)


## DNA ================================
class GenPosClassifier(SubClassifier):
    """Genomic position of SNVs: profile similarity to each class, then logistic regression"""

    name = SUB_CLF_NAMES.GEN_POS

    def __init__(
        self,
        model: Any = None,
        noise_counts: int | float = 500,
        count_ceiling: int | float = 10_000,
        non_best_exponent: int | float = 5,
    ):
        self.model = model
        self.noise_counts = noise_counts
        self.count_ceiling = count_ceiling
        self.non_best_exponent = non_best_exponent

    def _default_model(self) -> LogisticRegression:
        return dna_logistic_regression()

    def _fit_features(self, X: pd.DataFrame, y: pd.Series) -> tuple[pd.DataFrame, pd.Series]:
        self.noise_adder_ = NoiseProfileAdder(
            agg_func="sum", count_ceiling=self.count_ceiling, noise_counts=self.noise_counts
        ).fit(X, y)
        X = self.noise_adder_.transform(X)

        self.profile_similarity_ = ProfileSimilarityTransformer(
            agg_func="sum", count_ceiling=self.count_ceiling, feature_prefix=f"{self.name}."
        ).fit(X, y)
        X = self.profile_similarity_.transform(X)

        self.non_best_scaler_ = NonBestSimilarityScaler(exponent=self.non_best_exponent)
        X = self.non_best_scaler_.transform(X)

        return X, y

    def _transform_features(self, X: pd.DataFrame) -> pd.DataFrame:
        X = self.noise_adder_.transform(X)
        X = self.profile_similarity_.transform(X)
        X = self.non_best_scaler_.transform(X)
        return X


class Snv96Classifier(SubClassifier):
    """SNV trinucleotide context (96 channels): log-transformed counts, then logistic regression"""

    name = SUB_CLF_NAMES.SNV96

    def __init__(
        self,
        model: Any = None,
        noise_counts: int | float = 500,
    ):
        self.model = model
        self.noise_counts = noise_counts

    def _default_model(self) -> LogisticRegression:
        return dna_logistic_regression()

    def _fit_features(self, X: pd.DataFrame, y: pd.Series) -> tuple[pd.DataFrame, pd.Series]:
        self.noise_adder_ = NoiseProfileAdder(agg_func="median", noise_counts=self.noise_counts).fit(X, y)
        X = self.noise_adder_.transform(X)

        self.log1p_ = Log1pTransformer()
        X = self.log1p_.transform(X)

        return X, y

    def _transform_features(self, X: pd.DataFrame) -> pd.DataFrame:
        X = self.noise_adder_.transform(X)
        X = self.log1p_.transform(X)
        return X


class EventClassifier(SubClassifier):
    """
    Events: drivers, fusions, viruses, traits, SV counts and TMB

    Two column groups are processed separately, then concatenated in this order:
    - drivers, fusions, viruses and traits: chi2 feature selection
    - SV counts and TMB: log transform, then scaling by the training maximum

    Event columns in neither group are not used, as in pycuppa.
    """

    name = SUB_CLF_NAMES.EVENT

    SELECTED_PATTERN: ClassVar[str] = "^event[.](?:driver|fusion|virus|trait)"
    SCALED_PATTERN: ClassVar[str] = "^event[.](?:sv|tmb)"

    def __init__(
        self,
        model: Any = None,
        chi2_threshold: float = 0.001,
    ):
        self.model = model
        self.chi2_threshold = chi2_threshold

    def _default_model(self) -> LogisticRegression:
        return dna_logistic_regression()

    def _fit_features(self, X: pd.DataFrame, y: pd.Series) -> tuple[pd.DataFrame, pd.Series]:
        self.chi2_selector_ = Chi2FeatureSelector(mode="fdr", threshold=self.chi2_threshold)
        self.chi2_selector_.fit(select_columns(X, self.SELECTED_PATTERN), y) ## Chi2FeatureSelector.fit() returns None

        self.log1p_ = Log1pTransformer()
        self.max_scaler_ = MaxScaler(clip=True).fit(self.log1p_.transform(select_columns(X, self.SCALED_PATTERN)))

        return self._transform_features(X), y

    def _transform_features(self, X: pd.DataFrame) -> pd.DataFrame:
        X_selected = self.chi2_selector_.transform(select_columns(X, self.SELECTED_PATTERN))
        X_scaled = self.max_scaler_.transform(self.log1p_.transform(select_columns(X, self.SCALED_PATTERN)))
        return pd.concat([X_selected, X_scaled], axis="columns")


## RNA ================================
class _RnaSubClassifier(SubClassifier):
    """
    Shared steps of the RNA sub-classifiers: drop samples without RNA data, chi2 feature selection on max-scaled
    features, profile similarity to each class, then logistic regression
    """

    chi2_threshold: float
    non_best_exponent: int | float

    def _default_model(self) -> LogisticRegression:
        return rna_logistic_regression()

    def _fit_features(self, X: pd.DataFrame, y: pd.Series) -> tuple[pd.DataFrame, pd.Series]:
        self.na_filter_ = NaRowFilter(pattern=self.feature_pattern(), use_first_col=True, show_warnings=True)
        X, y = self.na_filter_.transform(X, y)

        self.chi2_selector_ = MaxScaledChi2FeatureSelector(mode="fdr", threshold=self.chi2_threshold, clip=True).fit(X, y)
        X = self.chi2_selector_.transform(X, y)

        self.profile_similarity_ = ProfileSimilarityTransformer(agg_func="mean", feature_prefix=f"{self.name}.").fit(X, y)
        X = self.profile_similarity_.transform(X)

        self.non_best_scaler_ = NonBestSimilarityScaler(exponent=self.non_best_exponent)
        X = self.non_best_scaler_.transform(X)

        return X, y

    def _transform_features(self, X: pd.DataFrame) -> pd.DataFrame:
        X = self.na_filter_.transform(X)
        X = self.chi2_selector_.transform(X, None) ## MaxScaledChi2FeatureSelector.transform() requires `y`
        X = self.profile_similarity_.transform(X)
        X = self.non_best_scaler_.transform(X)
        return X


class GeneExpClassifier(_RnaSubClassifier):
    """Gene expression"""

    name = SUB_CLF_NAMES.GENE_EXP

    def __init__(
        self,
        model: Any = None,
        chi2_threshold: float = 0.001,
        non_best_exponent: int | float = 5,
    ):
        self.model = model
        self.chi2_threshold = chi2_threshold
        self.non_best_exponent = non_best_exponent


class AltSjClassifier(_RnaSubClassifier):
    """
    Alternative splice junctions

    The features are expected to be log-transformed already. pycuppa does this when loading the data, so that the
    features are not transformed twice.
    """

    name = SUB_CLF_NAMES.ALT_SJ

    def __init__(
        self,
        model: Any = None,
        chi2_threshold: float = 0.001,
        non_best_exponent: int | float = 2,
    ):
        self.model = model
        self.chi2_threshold = chi2_threshold
        self.non_best_exponent = non_best_exponent


SUB_CLASSIFIERS: tuple[type[SubClassifier], ...] = (
    GenPosClassifier,
    Snv96Classifier,
    EventClassifier,
    GeneExpClassifier,
    AltSjClassifier,
)
