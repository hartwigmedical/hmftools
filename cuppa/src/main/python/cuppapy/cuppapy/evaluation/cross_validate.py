"""
Running models on saved folds, and a wrapper that runs the current CUPPA (pycuppa) the same way
"""

from __future__ import annotations

import inspect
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
    if not (X.index.equals(y.index) and y.index.equals(folds.index)):
        raise ValueError("`X`, `y` and `folds` must have the same index")
    if groups is not None and not groups.index.equals(y.index):
        raise ValueError("`groups` must have the same index as `y`")

    classes = np.sort(y.unique())
    frames = []
    for fold in sorted(folds.unique()):
        test = (folds == fold).to_numpy()
        model = clone(estimator)

        fit_kwargs = {}
        if groups is not None and _fit_accepts_groups(model):
            fit_kwargs["groups"] = groups[~test]
        model.fit(X[~test], y[~test], **fit_kwargs)

        proba = _proba_frame(model, X[test]).reindex(index=X.index[test])
        if proba.isna().any(axis=1).any():
            raise ValueError("Fold %s: the model returned no probabilities for some samples" % fold)
        proba = proba.reindex(columns=classes, fill_value=0.0)

        proba.insert(0, TRUE_COLUMN, y[test])
        proba.insert(0, FOLD_COLUMN, fold)
        frames.append(proba)

    predictions = pd.concat(frames).loc[y.index]
    predictions.index.name = "sample_id"
    return predictions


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
