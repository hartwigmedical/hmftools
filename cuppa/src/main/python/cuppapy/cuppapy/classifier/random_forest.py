"""
Random forest models that take the sub-classifier features directly, with no meta-classifier layer

The sub-classifier classes act as feature builders: each one's components (profile similarity, chi2 selection, log
transforms...) turn its columns into features, as they do before their own logistic regression. The features of all
builders are concatenated and go into one scikit-learn `RandomForestClassifier`.

Two ways of handling samples without RNA data:

- `CuppaRandomForest`: one forest for all samples. A missing RNA value contributes nothing to the probability: for a
  sample without RNA, each tree follows the sample's own path at DNA splits, and at RNA splits goes both ways, each
  weighted by the share of RNA-having training samples that went that way. The prediction then doesn't depend on RNA
  at all.
- `TwoModelRandomForest`: a DNA-only forest for samples without RNA, and a DNA+RNA forest, trained on the samples with
  RNA, for the others.

Both follow scikit-learn's estimator conventions (`__init__` only stores its parameters), so `sklearn.base.clone()` and
the functions built on it, such as `cross_val_predict()`, work on them.
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from sklearn.base import BaseEstimator, ClassifierMixin, clone
from sklearn.ensemble import RandomForestClassifier
from sklearn.utils.validation import check_is_fitted

from cuppapy.classifier.sub_classifiers import (
    AltSjClassifier,
    EventClassifier,
    GeneExpClassifier,
    GenPosClassifier,
    Snv96Classifier,
    SubClassifier,
)

## Stands in for missing values during training. Training on all samples needs a value there: scikit-learn 1.3's
## random forest refuses NaN. It must sit below every observed value of the features that can be missing (checked in
## fit()), so that a split on it separates "has RNA" from "no RNA" and nothing else.
MISSING_PLACEHOLDER = -1.0


def default_random_forest() -> RandomForestClassifier:
    """Starting settings, not tuned: tuning happens in the evaluation harness, with nested cross-validation"""
    return RandomForestClassifier(
        n_estimators=500, max_features="sqrt", class_weight="balanced", n_jobs=-1, random_state=0
    )


def default_dna_builders() -> list[SubClassifier]:
    return [GenPosClassifier(), Snv96Classifier(), EventClassifier()]


def default_rna_builders() -> list[SubClassifier]:
    return [GeneExpClassifier(), AltSjClassifier()]


## Averaging over splits on missing features ================================
def averaged_tree_proba(
    tree: Any,
    X: NDArray,
    feature_is_missing: NDArray,
    left_fraction: NDArray,
) -> NDArray:
    """
    Class probabilities from one fitted decision tree, for samples that all miss the same features

    At a split on a feature the samples have, each sample goes its own way. At a split on a missing feature, it goes
    both ways: a share `left_fraction[node]` of its weight to the left child, the rest to the right. The result is the
    weighted average of the class proportions in the leaves reached.

    Parameters
    ----------
    tree: sklearn.tree._tree.Tree
        `estimator.tree_` of a fitted DecisionTreeClassifier

    X: array of shape (n_samples, n_features)
        Feature values. Values of missing features are never read.

    feature_is_missing: bool array of shape (n_features,)

    left_fraction: array of shape (n_nodes,)
        Share of the weight sent left at each node. Only read at splits on missing features.

    Returns
    -------
    array of shape (n_samples, n_classes)
    """
    children_left, children_right = tree.children_left, tree.children_right
    feature, threshold = tree.feature, tree.threshold

    is_leaf = children_left == -1
    averaged_node = np.zeros(tree.node_count, dtype=bool)
    averaged_node[~is_leaf] = feature_is_missing[feature[~is_leaf]]

    leaf_values = tree.value[:, 0, :]
    leaf_proba = leaf_values / leaf_values.sum(axis=1, keepdims=True)

    proba = np.zeros((X.shape[0], leaf_proba.shape[1]))

    ## Walk all samples down the tree together, one level per iteration. Each entry is (sample, node, weight)
    sample = np.arange(X.shape[0])
    node = np.zeros(X.shape[0], dtype=np.intp)
    weight = np.ones(X.shape[0])

    while sample.size > 0:
        at_leaf = is_leaf[node]
        np.add.at(proba, sample[at_leaf], weight[at_leaf, None] * leaf_proba[node[at_leaf]])
        sample, node, weight = sample[~at_leaf], node[~at_leaf], weight[~at_leaf]

        averaged = averaged_node[node]

        ## Followed: each sample goes its own way
        s_f, n_f, w_f = sample[~averaged], node[~averaged], weight[~averaged]
        goes_left = X[s_f, feature[n_f]] <= threshold[n_f]
        next_f = np.where(goes_left, children_left[n_f], children_right[n_f])

        ## Averaged: both ways, weighted
        s_a, n_a, w_a = sample[averaged], node[averaged], weight[averaged]
        frac = left_fraction[n_a]

        sample = np.concatenate([s_f, s_a, s_a])
        node = np.concatenate([next_f, children_left[n_a], children_right[n_a]])
        weight = np.concatenate([w_f, w_a * frac, w_a * (1 - frac)])

        nonzero = weight > 0
        sample, node, weight = sample[nonzero], node[nonzero], weight[nonzero]

    return proba


def left_fraction_by_present_samples(tree_estimator: Any, X: NDArray, is_present: NDArray) -> NDArray:
    """
    For each node: the share of the samples in `X[is_present]` reaching it that go to its left child

    Nodes no such sample reaches (or leaves) fall back to the tree's own training counts, so that the value is always
    defined.
    """
    tree = tree_estimator.tree_
    children_left, children_right = tree.children_left, tree.children_right
    internal = children_left != -1

    counts = np.asarray(tree_estimator.decision_path(X[is_present]).sum(axis=0)).ravel().astype(float)
    own_counts = tree.weighted_n_node_samples

    left_fraction = np.full(tree.node_count, np.nan)
    left = counts[children_left[internal]]
    total = left + counts[children_right[internal]]
    own_left = own_counts[children_left[internal]] / own_counts[internal]
    with np.errstate(invalid="ignore", divide="ignore"):
        left_fraction[internal] = np.where(total > 0, left / total, own_left)

    return left_fraction


## Single forest ================================
class CuppaRandomForest(ClassifierMixin, BaseEstimator):
    """
    One random forest on the features of all sub-classifiers, for samples with and without RNA

    Parameters
    ----------
    builders: list of SubClassifier, default None
        Feature builders, used for their components only (their own models are never trained). None means all five
        sub-classifiers with their default settings. Each is cloned in `fit()`.

    model: classifier, default None
        A `RandomForestClassifier` (or any forest with `estimators_` of scikit-learn decision trees). None means
        `default_random_forest()`. Cloned in `fit()`.

    Fitted attributes
    -----------------
    builders_, model_, classes_
    feature_names_: names of the model's input columns, in order
    feature_block_: for each model input column, the index of the builder that made it
    optional_blocks_: indices of the builders that some training samples have no features for (the RNA builders)
    left_fractions_: per tree, per node, the share of training samples with the split feature's block that went left
    """

    def __init__(self, builders: Sequence[SubClassifier] | None = None, model: Any = None):
        self.builders = builders
        self.model = model

    ## Features ----------------
    def _concat_blocks(self, blocks: list[pd.DataFrame], index: pd.Index) -> tuple[pd.DataFrame, NDArray]:
        """
        Joins the builders' outputs, one row per sample in `index` (NaN where a builder returned no row), and returns
        which blocks each sample misses, as a bool array of shape (n_samples, n_blocks)
        """
        blocks = [block.reindex(index) for block in blocks]
        features = pd.concat(blocks, axis="columns")

        if features.columns.duplicated().any():
            raise ValueError("Feature names of the builders overlap: %s" % features.columns[features.columns.duplicated()].tolist())

        block_is_missing = np.column_stack([block.isna().all(axis=1).to_numpy() for block in blocks])
        partially_missing = np.column_stack([
            block.isna().any(axis=1).to_numpy() & ~block.isna().all(axis=1).to_numpy() for block in blocks
        ])
        if partially_missing.any():
            raise ValueError("Some samples have NaN in only part of a builder's features: a block must be complete or absent")

        return features, block_is_missing

    def _model_input(self, features: pd.DataFrame) -> NDArray:
        return features.fillna(MISSING_PLACEHOLDER).to_numpy()

    def transform_features(self, X: pd.DataFrame) -> tuple[pd.DataFrame, NDArray]:
        """
        Model input for `X` (NaN where a sample has no features from a builder), and which builders each sample misses
        """
        check_is_fitted(self, "model_")
        features, block_is_missing = self._concat_blocks([builder.transform_features(X) for builder in self.builders_], X.index)
        return features[self.feature_names_], block_is_missing

    ## Fit ----------------
    def fit(self, X: pd.DataFrame, y: pd.Series) -> "CuppaRandomForest":
        builders = default_dna_builders() + default_rna_builders() if self.builders is None else self.builders
        self.builders_ = [clone(builder) for builder in builders]

        blocks = [builder.fit_features(X, y)[0] for builder in self.builders_]
        features, block_is_missing = self._concat_blocks(blocks, X.index)

        self.feature_names_ = features.columns
        self.feature_block_ = np.concatenate([np.full(block.shape[1], i) for i, block in enumerate(blocks)])
        self.optional_blocks_ = np.flatnonzero(block_is_missing.any(axis=0))

        for i in self.optional_blocks_:
            observed_min = np.nanmin(features.loc[:, self.feature_block_ == i].to_numpy())
            if observed_min <= MISSING_PLACEHOLDER:
                raise ValueError(
                    "Builder %s has values <= MISSING_PLACEHOLDER (%s): splits on the placeholder would mix samples "
                    "with and without the block" % (type(self.builders_[i]).__name__, MISSING_PLACEHOLDER)
                )

        X_model = self._model_input(features)
        self.model_ = clone(default_random_forest() if self.model is None else self.model)
        self.model_.fit(X_model, y)
        self.classes_ = self.model_.classes_

        ## Share going left at splits on an optional block's features, counted over the training samples that have
        ## that block (not the tree's own counts, which include the samples without it, all sent the placeholder's way)
        self.left_fractions_ = []
        for tree_estimator in self.model_.estimators_:
            tree = tree_estimator.tree_
            left_fraction = np.full(tree.node_count, np.nan)
            internal = tree.children_left != -1
            for i in self.optional_blocks_:
                splits_on_block = internal & np.isin(tree.feature, np.flatnonzero(self.feature_block_ == i))
                if splits_on_block.any():
                    block_fraction = left_fraction_by_present_samples(tree_estimator, X_model, ~block_is_missing[:, i])
                    left_fraction[splits_on_block] = block_fraction[splits_on_block]
            self.left_fractions_.append(left_fraction)

        return self

    ## Predict ----------------
    def predict_proba(self, X: pd.DataFrame) -> pd.DataFrame:
        """
        Returns
        -------
        pandas DataFrame of shape (n_samples, n_classes)
            Probability per sample (row) and class (column). Samples with every block get the forest's ordinary
            prediction; the others get the averaged one.
        """
        features, block_is_missing = self.transform_features(X)

        unexpected = block_is_missing[:, np.setdiff1d(np.arange(block_is_missing.shape[1]), self.optional_blocks_)]
        if unexpected.any():
            raise ValueError("Some samples miss a builder's features that every training sample had")

        X_model = self._model_input(features)
        proba = np.zeros((len(X), len(self.classes_)))

        complete = ~block_is_missing.any(axis=1)
        if complete.any():
            proba[complete] = self.model_.predict_proba(X_model[complete])

        ## One pass per combination of missing blocks (in practice: RNA missing)
        patterns = np.unique(block_is_missing[~complete], axis=0)
        for pattern in patterns:
            rows = (block_is_missing == pattern).all(axis=1)
            proba[rows] = self.averaged_proba(X_model[rows], feature_is_missing=pattern[self.feature_block_])

        return pd.DataFrame(proba, index=X.index, columns=self.classes_)

    def averaged_proba(self, X_model: NDArray, feature_is_missing: NDArray) -> NDArray:
        """
        Forest probabilities with splits on `feature_is_missing` features averaged over, for model input `X_model`.
        With no missing features this equals `model_.predict_proba()`.
        """
        check_is_fitted(self, "model_")
        proba = np.zeros((X_model.shape[0], len(self.classes_)))
        for tree_estimator, left_fraction in zip(self.model_.estimators_, self.left_fractions_):
            proba += averaged_tree_proba(tree_estimator.tree_, X_model, feature_is_missing, left_fraction)
        return proba / len(self.model_.estimators_)

    def predict(self, X: pd.DataFrame) -> pd.Series:
        """Class with the highest probability, per sample"""
        return self.predict_proba(X).idxmax(axis=1)


## Two forests ================================
class TwoModelRandomForest(ClassifierMixin, BaseEstimator):
    """
    A DNA-only forest for samples without RNA, and a DNA+RNA forest for samples with RNA

    The DNA-only forest is trained on all samples, the DNA+RNA forest on the samples with RNA only.

    Parameters
    ----------
    dna_builders, rna_builders: lists of SubClassifier, default None
        None means the three DNA and the two RNA sub-classifiers with their default settings.

    model: classifier, default None
        Used for both forests (cloned). None means `default_random_forest()`.
    """

    def __init__(
        self,
        dna_builders: Sequence[SubClassifier] | None = None,
        rna_builders: Sequence[SubClassifier] | None = None,
        model: Any = None,
    ):
        self.dna_builders = dna_builders
        self.rna_builders = rna_builders
        self.model = model

    def _rna_builders(self) -> list[SubClassifier]:
        return default_rna_builders() if self.rna_builders is None else list(self.rna_builders)

    def has_rna(self, X: pd.DataFrame) -> pd.Series:
        """Samples with data for every RNA builder. Like the RNA sub-classifiers, looks at each one's first column"""
        return pd.concat(
            [builder.select_features(X).iloc[:, 0].notna() for builder in self._rna_builders()], axis="columns"
        ).all(axis=1)

    def fit(self, X: pd.DataFrame, y: pd.Series) -> "TwoModelRandomForest":
        dna_builders = default_dna_builders() if self.dna_builders is None else list(self.dna_builders)

        self.dna_model_ = CuppaRandomForest(builders=dna_builders, model=self.model).fit(X, y)

        with_rna = self.has_rna(X)
        self.dna_rna_model_ = CuppaRandomForest(builders=dna_builders + self._rna_builders(), model=self.model)
        self.dna_rna_model_.fit(X[with_rna], y[with_rna])

        self.classes_ = self.dna_model_.classes_
        return self

    def predict_proba(self, X: pd.DataFrame) -> pd.DataFrame:
        """
        Returns
        -------
        pandas DataFrame of shape (n_samples, n_classes)
            From the DNA+RNA forest for samples with RNA, from the DNA-only forest for the others. Classes the DNA+RNA
            forest never saw get probability 0 there.
        """
        check_is_fitted(self, "dna_model_")
        with_rna = self.has_rna(X)
        parts = []
        if (~with_rna).any():
            parts.append(self.dna_model_.predict_proba(X[~with_rna]))
        if with_rna.any():
            parts.append(self.dna_rna_model_.predict_proba(X[with_rna]).reindex(columns=self.classes_, fill_value=0.0))
        return pd.concat(parts).loc[X.index]

    def predict(self, X: pd.DataFrame) -> pd.Series:
        """Class with the highest probability, per sample"""
        return self.predict_proba(X).idxmax(axis=1)
