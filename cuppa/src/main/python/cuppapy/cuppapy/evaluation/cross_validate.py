"""
Running models on saved folds, and a wrapper that runs the current CUPPA (pycuppa) the same way
"""

from __future__ import annotations

import inspect
from collections.abc import Callable, Mapping
from typing import Any

import numpy as np
import pandas as pd
from sklearn.base import BaseEstimator, ClassifierMixin, clone
from sklearn.utils.validation import check_is_fitted

from cuppapy.constants import DEFAULT_FUSION_OVERRIDES_PATH

## Columns of a predictions table that aren't class probabilities
FOLD_COLUMN = "fold"
TRUE_COLUMN = "true"
META_COLUMNS = (FOLD_COLUMN, TRUE_COLUMN)


def _fit_accepts_groups(estimator: Any) -> bool:
    return "groups" in inspect.signature(estimator.fit).parameters


def _proba_frame(model: Any, X: pd.DataFrame) -> pd.DataFrame:
    """predict_proba as a DataFrame (index = X's, columns = classes), whatever the model returns"""
    proba = model.predict_proba(X)
    if not isinstance(proba, pd.DataFrame):
        proba = pd.DataFrame(proba, index=X.index, columns=model.classes_)
    return proba


def cross_val_predictions(
    estimator: Any,
    X: pd.DataFrame,
    y: pd.Series,
    folds: pd.Series,
    groups: pd.Series | None = None,
) -> pd.DataFrame:
    """
    Held-out probabilities for every sample: for each fold, a fresh copy of `estimator` is trained on the other folds
    and predicts this one

    Parameters
    ----------
    estimator:
        Any classifier with fit() and predict_proba(). Cloned per fold
    X, y:
        Features and class per sample
    folds: pandas Series of int
        Fold per sample, same index as `y` (see `assign_folds()` / `load_folds()`)
    groups: pandas Series, default None
        Patient per sample. Passed to `fit()` for the training folds when its signature has a `groups` parameter (e.g.
        the random forests' inner-CV calibration)

    Returns
    -------
    pandas DataFrame, index = sample id
        Columns "fold" and "true", then one probability column per class in `y` (sorted). A class a fold's model never
        saw gets 0.
    """
    return cross_val_predictions_with_variants(estimator, X, y, folds, groups)[AS_IS]


AS_IS = "as is"

## A variant of a fold's test samples: (X_train, y_train, X_test, y_test) -> the test samples to predict, changed. It
## may return only some of the test rows (e.g. only the samples without RNA). y_test is for choosing how to change a
## sample (e.g. borrowing from another class), never to be put into the features
TestVariant = Callable[[pd.DataFrame, pd.Series, pd.DataFrame, pd.Series], pd.DataFrame]


def cross_val_predictions_with_variants(
    estimator: Any,
    X: pd.DataFrame,
    y: pd.Series,
    folds: pd.Series,
    groups: pd.Series | None = None,
    variants: Mapping[str, TestVariant] | None = None,
) -> dict[str, pd.DataFrame]:
    """
    `cross_val_predictions()`, plus each fold's model predicting changed copies of its test samples, without refitting

    Returns
    -------
    dict: "as is" -> the predictions of `cross_val_predictions()`; variant name -> a predictions table of the same
    format, for the samples the variant returned
    """
    if not (X.index.equals(y.index) and y.index.equals(folds.index)):
        raise ValueError("`X`, `y` and `folds` must have the same index")
    if groups is not None and not groups.index.equals(y.index):
        raise ValueError("`groups` must have the same index as `y`")
    variants = dict(variants or {})
    if AS_IS in variants:
        raise ValueError("%r is reserved for the unchanged predictions" % AS_IS)

    classes = np.sort(y.unique())
    frames: dict[str, list[pd.DataFrame]] = {name: [] for name in [AS_IS, *variants]}

    def table(model: Any, X_test: pd.DataFrame, fold: Any) -> pd.DataFrame:
        proba = _proba_frame(model, X_test).reindex(index=X_test.index)
        if proba.isna().any(axis=1).any():
            raise ValueError("Fold %s: the model returned no probabilities for some samples" % fold)
        proba = proba.reindex(columns=classes, fill_value=0.0)
        proba.insert(0, TRUE_COLUMN, y.loc[X_test.index])
        proba.insert(0, FOLD_COLUMN, fold)
        return proba

    for fold in sorted(folds.unique()):
        test = (folds == fold).to_numpy()
        model = clone(estimator)

        fit_kwargs = {}
        if groups is not None and _fit_accepts_groups(model):
            fit_kwargs["groups"] = groups[~test]
        model.fit(X[~test], y[~test], **fit_kwargs)

        frames[AS_IS].append(table(model, X[test], fold))
        for name, variant in variants.items():
            X_variant = variant(X[~test], y[~test], X[test], y[test])
            if not X_variant.index.isin(X.index[test]).all():
                raise ValueError("Variant %r returned samples that aren't in the test fold" % name)
            if len(X_variant):
                frames[name].append(table(model, X_variant, fold))

    result = {}
    for name, parts in frames.items():
        predictions = pd.concat(parts) if parts else pd.DataFrame(columns=[FOLD_COLUMN, TRUE_COLUMN, *classes])
        order = y.index[y.index.isin(predictions.index)]
        predictions = predictions.loc[order]
        predictions.index.name = "sample_id"
        result[name] = predictions
    return result


## Current CUPPA ================================
class PycuppaBaseline(ClassifierMixin, BaseEstimator):
    """
    The current CUPPA: pycuppa's `CuppaClassifier` (LR stack), trained the way its training runner does

    - Missing values are filled with `na_fill_value` (0, pycuppa's TRAIN_NA_FILL_VALUE, training_runner.py:129) before
      fitting and before predicting, as pycuppa's own cross-validation does. Whether this sends DNA-only samples
      through the RNA classifiers as all-zero expression is ticket G.
    - Output per sample: the "combined" (DNA x RNA) probabilities where they exist, else "dna_combined".

    Needs pycuppa installed in the same environment. Imported in `fit()`, so cuppapy doesn't depend on it otherwise.
    """

    def __init__(
        self,
        fusion_overrides_path: str | None = DEFAULT_FUSION_OVERRIDES_PATH,
        na_fill_value: float = 0.0,
        clf_name: str = "combined",
        fallback_clf_name: str = "dna_combined",
    ):
        self.fusion_overrides_path = fusion_overrides_path
        self.na_fill_value = na_fill_value
        self.clf_name = clf_name
        self.fallback_clf_name = fallback_clf_name

    def fit(self, X: pd.DataFrame, y: pd.Series) -> "PycuppaBaseline":
        from cuppa.classifier.cuppa_classifier import CuppaClassifier

        self.model_ = CuppaClassifier(fusion_overrides_path=self.fusion_overrides_path, verbose=False)
        self.model_.fit(X.fillna(self.na_fill_value), y)
        self.classes_ = np.asarray(self.model_.classes_)
        return self

    def predict_proba(self, X: pd.DataFrame) -> pd.DataFrame:
        check_is_fitted(self, "model_")
        probs = self.model_.predict_proba(X.fillna(self.na_fill_value))

        ## Long format, index (sample_id, clf_group, clf_name) -> one table per classifier, index = sample id
        long = probs.reset_index()
        long["sample_id"] = long["sample_id"].astype(object)
        by_clf = {
            name: long[long["clf_name"] == name].set_index("sample_id")[list(self.classes_)]
            for name in (self.clf_name, self.fallback_clf_name)
        }

        main = by_clf[self.clf_name].reindex(X.index)
        fallback = by_clf[self.fallback_clf_name].reindex(X.index)
        use_fallback = main.isna().all(axis=1)
        main[use_fallback] = fallback[use_fallback]

        main.columns.name = None
        main.index.name = X.index.name
        return main.astype(float)

    def predict(self, X: pd.DataFrame) -> pd.Series:
        return self.predict_proba(X).idxmax(axis=1)
