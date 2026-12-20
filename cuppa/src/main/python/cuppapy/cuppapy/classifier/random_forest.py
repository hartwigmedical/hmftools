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

The forest's probabilities then go through the same steps as pycuppa's meta-classifier output, in the same order:
calibration, the fusion override, the sex filter.

Calibration learns from held-out probabilities: a forest scores its own training samples near 1.0 for the true class,
so calibrating on those (as pycuppa does with its logistic regressions) would be badly wrong. Two sources are
available (`calibration_data`):
- "oob": out-of-bag. Each tree is trained on a bootstrap resample, so each training sample has trees that never saw
  it; their average is a held-out prediction, at no extra training cost. The feature builders (profiles, chi2
  selection) are still fitted on all samples, including the one being predicted.
- "inner_cv": the whole model, builders included, is refitted inside an inner cross-validation. Fully held out, at
  about `calibration_folds` times the training cost.

Both classes follow scikit-learn's estimator conventions (`__init__` only stores its parameters), so
`sklearn.base.clone()` and the functions built on it, such as `cross_val_predict()`, work on them.
"""

from __future__ import annotations

import logging
from typing import Any, Literal, Sequence

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from sklearn.base import BaseEstimator, ClassifierMixin, clone
from sklearn.ensemble import RandomForestClassifier
## Private, but it's how scikit-learn 1.3's own out-of-bag score finds each tree's unused samples. From 1.4 the
## forest has a public `estimators_samples_`: switch to it when the scikit-learn pin is raised
from sklearn.ensemble._forest import _generate_unsampled_indices, _get_n_samples_bootstrap
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.utils.validation import check_is_fitted

from cuppapy.classifier.sub_classifiers import (
    AltSjClassifier,
    EventClassifier,
    GeneExpClassifier,
    GenPosClassifier,
    Snv96Classifier,
    SubClassifier,
)
from cuppapy.components.calibration import RollingAvgCalibration
from cuppapy.components.prob_overriders import FusionProbOverrider, SexProbFilter
from cuppapy.constants import DEFAULT_FUSION_OVERRIDES_PATH, FUSION_FEATURE_PATTERN, SEX_FEATURE_NAME

logger = logging.getLogger(__name__)

## Stands in for missing values during training. Training on all samples needs a value there: scikit-learn 1.3's
## random forest refuses NaN. It must sit below every observed value of the features that can be missing (checked in
## fit()), so that a split on it separates "has RNA" from "no RNA" and nothing else.
MISSING_PLACEHOLDER = -1.0


def default_random_forest() -> RandomForestClassifier:
    """Starting settings, not tuned: tuning happens in the evaluation harness, with nested cross-validation"""
    return RandomForestClassifier(
        n_estimators=500, max_features="sqrt", class_weight="balanced", n_jobs=-1, random_state=0
    )


def default_calibrator() -> RollingAvgCalibration:
    """Same settings as pycuppa's meta-classifier calibrators"""
    return RollingAvgCalibration(kernel="gaussian", window_size="variable", min_true_samples=10)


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


## Calibration and overrides ================================
def apply_calibrator(calibrator: RollingAvgCalibration, proba: pd.DataFrame) -> pd.DataFrame:
    """
    `calibrator` applied to each class column, then rows rescaled to sum to 1, as `RollingAvgCalibration.predict_proba()`
    does. A class the calibrator never saw (no sample of it in the calibration data) is passed through unchanged
    instead of raising.
    """
    calibrated = proba.copy()
    for class_name in proba.columns:
        if class_name in calibrator.calibrators:
            calibrated[class_name] = calibrator.calibrators[class_name].predict(proba[class_name].to_numpy())
    return calibrated.div(calibrated.sum(axis=1), axis=0)


def apply_overrides(
    proba: pd.DataFrame,
    X: pd.DataFrame,
    fusion_overrides: pd.DataFrame | None,
    sex_filter: bool,
) -> pd.DataFrame:
    """
    The fusion override, then the sex filter, as in pycuppa's DNA meta-classifier

    Unlike a logistic regression, a forest can give a class exactly 1.0. If the sex filter zeroes such a class (e.g. a
    female sample at 100% prostate), nothing is left to renormalise. Those samples keep their unfiltered probabilities,
    and a warning names them: the prediction and the sex call conflict, which is better flagged than hidden.
    """
    if fusion_overrides is not None:
        ## pycuppa's overrider crashes on a sample whose fusion targets a class the model doesn't have (e.g. with a
        ## coarser class list), so those override rows are dropped first
        unknown = ~fusion_overrides["target_class"].isin(proba.columns)
        if unknown.any():
            logger.warning(
                "Fusion overrides skipped, target classes not among the model's classes: %s",
                ", ".join(sorted(fusion_overrides.loc[unknown, "target_class"].unique())),
            )
            fusion_overrides = fusion_overrides[~unknown]

    if fusion_overrides is not None and len(fusion_overrides) > 0:
        overrider = FusionProbOverrider(
            sample_fusions=X.loc[proba.index].filter(regex=FUSION_FEATURE_PATTERN),
            overrides=fusion_overrides,
            mask_base_value=0.01,
        )
        proba = overrider.transform(proba)

    if sex_filter:
        if SEX_FEATURE_NAME not in X.columns:
            raise ValueError("Sex filter is on, but X has no %s column" % SEX_FEATURE_NAME)
        filtered = SexProbFilter(sample_sexes=X.loc[proba.index, SEX_FEATURE_NAME].astype(bool)).transform(proba)

        conflicting = ~np.isfinite(filtered.to_numpy()).all(axis=1)
        if conflicting.any():
            logger.warning(
                "Sex filter skipped for %i sample(s): all their probability is on classes of the other sex: %s",
                conflicting.sum(), ", ".join(map(str, proba.index[conflicting])),
            )
            filtered[conflicting] = proba[conflicting]
        proba = filtered

    return proba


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
        `default_random_forest()`. Cloned in `fit()`. Out-of-bag calibration needs `bootstrap=True` (the default).

    calibrate: bool
        Calibrate the probabilities (pycuppa's `RollingAvgCalibration`, same settings)

    calibration_data: "oob" or "inner_cv"
        Where the calibrators' held-out probabilities come from (see the module docstring)

    calibration_folds: int
        Number of inner folds for "inner_cv". Folds are grouped by patient when `fit()` gets `groups`

    calibrators: "by_rna" or "shared"
        "by_rna": one calibrator for samples with every block, fitted on their held-out forest probabilities, and one
        for samples missing a block, fitted on the held-out averaged (RNA ignored) probabilities of **all** samples.
        "shared": one calibrator for all, fitted on the held-out probability each sample would actually get. Only
        matters when some training samples miss a block.

    fusion_overrides_path: str or None
        Fusion overrides file (columns feat_prefix, feat_basename, target_class). None turns the override off

    sex_filter: bool
        Zero out male-only classes for female samples and vice versa. Needs the `event.trait.is_male` column in X

    Fitted attributes
    -----------------
    builders_, model_, classes_
    feature_names_: names of the model's input columns, in order
    feature_block_: for each model input column, the index of the builder that made it
    optional_blocks_: indices of the builders that some training samples have no features for (the RNA builders)
    left_fractions_: per tree, per node, the share of training samples that went left (at splits on an optional
        block: of the samples that have that block)
    calibrators_: dict of fitted RollingAvgCalibration: "complete" and "missing" (by_rna), or "shared"
    calibration_proba_: the held-out probabilities the calibrators were fitted on, kept for checking them
    fusion_overrides_: the overrides table, or None
    """

    def __init__(
        self,
        builders: Sequence[SubClassifier] | None = None,
        model: Any = None,
        calibrate: bool = True,
        calibration_data: Literal["oob", "inner_cv"] = "oob",
        calibration_folds: int = 5,
        calibrators: Literal["by_rna", "shared"] = "by_rna",
        fusion_overrides_path: str | None = DEFAULT_FUSION_OVERRIDES_PATH,
        sex_filter: bool = True,
    ):
        self.builders = builders
        self.model = model
        self.calibrate = calibrate
        self.calibration_data = calibration_data
        self.calibration_folds = calibration_folds
        self.calibrators = calibrators
        self.fusion_overrides_path = fusion_overrides_path
        self.sex_filter = sex_filter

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

    @property
    def _optional_feature_mask(self) -> NDArray:
        """True for the model input columns of the optional (RNA) blocks"""
        return np.isin(self.feature_block_, self.optional_blocks_)

    ## Fit ----------------
    def fit(self, X: pd.DataFrame, y: pd.Series, groups: pd.Series | None = None) -> "CuppaRandomForest":
        """
        Parameters
        ----------
        X: pandas DataFrame of shape (n_samples, n_features)
            Features of all sub-classifiers

        y: pandas Series of shape (n_samples,)
            Class label per sample

        groups: pandas Series of shape (n_samples,), default None
            Patient per sample. Only used by calibration_data="inner_cv", to keep a patient's samples in one fold
        """
        if self.calibration_data not in ("oob", "inner_cv"):
            raise ValueError("calibration_data must be 'oob' or 'inner_cv'")
        if self.calibrators not in ("by_rna", "shared"):
            raise ValueError("calibrators must be 'by_rna' or 'shared'")

        X_model, block_is_missing = self._fit_forest(X, y)

        if self.calibrate:
            if self.calibration_data == "oob":
                held_out = self._oob_proba(X_model, block_is_missing, X.index)
            else:
                held_out = self._inner_cv_proba(X, y, groups)
            self._fit_calibrators(held_out, block_is_missing, y)

        self.fusion_overrides_ = None if self.fusion_overrides_path is None else pd.read_table(self.fusion_overrides_path)

        return self

    def _fit_forest(self, X: pd.DataFrame, y: pd.Series) -> tuple[NDArray, NDArray]:
        """Builders, forest, and the left fractions for averaging. Returns the model input and the missing blocks"""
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

        ## Share going left at each split, for averaging. At splits on an optional block's features: counted over the
        ## training samples that have that block (not the tree's own counts, which include the samples without it, all
        ## sent the placeholder's way). Elsewhere: the tree's own training counts, so that averaging over any feature is
        ## defined (e.g. in an inner-CV forest whose training fold happened to have every block)
        self.left_fractions_ = []
        for tree_estimator in self.model_.estimators_:
            tree = tree_estimator.tree_
            internal = tree.children_left != -1
            left_fraction = np.full(tree.node_count, np.nan)
            left_fraction[internal] = (
                tree.weighted_n_node_samples[tree.children_left[internal]] / tree.weighted_n_node_samples[internal]
            )
            for i in self.optional_blocks_:
                splits_on_block = internal & np.isin(tree.feature, np.flatnonzero(self.feature_block_ == i))
                if splits_on_block.any():
                    block_fraction = left_fraction_by_present_samples(tree_estimator, X_model, ~block_is_missing[:, i])
                    left_fraction[splits_on_block] = block_fraction[splits_on_block]
            self.left_fractions_.append(left_fraction)

        return X_model, block_is_missing

    ## Held-out probabilities for calibration ----------------
    def _oob_proba(self, X_model: NDArray, block_is_missing: NDArray, index: pd.Index) -> dict[str, pd.DataFrame]:
        """
        Out-of-bag probabilities of the training samples, from the trees that didn't see each sample:
        - "complete": the ordinary forest probability, for samples with every block (NaN rows for the others)
        - "averaged": the probability with the optional blocks averaged over, for all samples (only if there are
          optional blocks)
        Samples that no tree left out get NaN rows.
        """
        if not getattr(self.model_, "bootstrap", False):
            raise ValueError("Out-of-bag calibration needs a forest trained with bootstrap=True")

        n_samples, n_classes = X_model.shape[0], len(self.classes_)
        n_bootstrap = _get_n_samples_bootstrap(n_samples, self.model_.max_samples)
        complete = ~block_is_missing.any(axis=1)
        optional = self._optional_feature_mask
        has_optional = optional.any()

        sums = {"complete": np.zeros((n_samples, n_classes)), "averaged": np.zeros((n_samples, n_classes))}
        counts = {"complete": np.zeros(n_samples), "averaged": np.zeros(n_samples)}

        for tree_estimator, left_fraction in zip(self.model_.estimators_, self.left_fractions_):
            out_of_bag = np.zeros(n_samples, dtype=bool)
            out_of_bag[_generate_unsampled_indices(tree_estimator.random_state, n_samples, n_bootstrap)] = True

            rows = out_of_bag & complete
            if rows.any():
                sums["complete"][rows] += tree_estimator.predict_proba(X_model[rows])
                counts["complete"][rows] += 1

            if has_optional and out_of_bag.any():
                sums["averaged"][out_of_bag] += averaged_tree_proba(tree_estimator.tree_, X_model[out_of_bag], optional, left_fraction)
                counts["averaged"][out_of_bag] += 1

        held_out = {}
        for key in (["complete", "averaged"] if has_optional else ["complete"]):
            with np.errstate(invalid="ignore", divide="ignore"):
                held_out[key] = pd.DataFrame(sums[key] / counts[key][:, None], index=index, columns=self.classes_)
        return held_out

    def _inner_cv_proba(self, X: pd.DataFrame, y: pd.Series, groups: pd.Series | None) -> dict[str, pd.DataFrame]:
        """
        Same output as `_oob_proba()`, but each sample's probabilities come from a model (builders and forest) refitted
        without it, in an inner cross-validation
        """
        if groups is not None:
            ## shuffle=False: StratifiedGroupKFold(shuffle=True) loses its stratification before scikit-learn 1.8
            splitter = StratifiedGroupKFold(n_splits=self.calibration_folds)
        else:
            splitter = StratifiedKFold(n_splits=self.calibration_folds, shuffle=True, random_state=0)

        has_optional = self._optional_feature_mask.any()
        held_out = {key: pd.DataFrame(np.nan, index=X.index, columns=self.classes_)
                    for key in (["complete", "averaged"] if has_optional else ["complete"])}

        for train, test in splitter.split(X, y, groups):
            inner = clone(self).set_params(calibrate=False, fusion_overrides_path=None, sex_filter=False)
            inner._fit_forest(X.iloc[train], y.iloc[train])

            features, block_is_missing = inner.transform_features(X.iloc[test])
            X_model = inner._model_input(features)
            test_index = X.index[test]

            complete = ~block_is_missing.any(axis=1)
            if complete.any():
                proba = pd.DataFrame(inner.model_.predict_proba(X_model[complete]), index=test_index[complete], columns=inner.classes_)
                held_out["complete"].loc[proba.index] = proba.reindex(columns=self.classes_, fill_value=0.0)

            if has_optional:
                optional = np.isin(inner.feature_block_, self.optional_blocks_)
                proba = pd.DataFrame(inner.averaged_proba(X_model, optional), index=test_index, columns=inner.classes_)
                held_out["averaged"].loc[test_index] = proba.reindex(columns=self.classes_, fill_value=0.0)

        return held_out

    def _fit_calibrators(self, held_out: dict[str, pd.DataFrame], block_is_missing: NDArray, y: pd.Series) -> None:
        complete = ~block_is_missing.any(axis=1)

        def fit_one(proba: pd.DataFrame) -> RollingAvgCalibration:
            proba = proba.dropna()  ## samples no tree left out
            return default_calibrator().fit(proba, y.loc[proba.index])

        if "averaged" not in held_out:
            calibration_proba = {"shared": held_out["complete"]}
        elif self.calibrators == "by_rna":
            calibration_proba = {"complete": held_out["complete"][complete], "missing": held_out["averaged"]}
        else:
            ## The probability each sample would actually get. Samples missing only some of the optional blocks are
            ## approximated by the fully averaged probability
            calibration_proba = {"shared": pd.concat([held_out["complete"][complete], held_out["averaged"][~complete]]).loc[y.index]}

        self.calibration_proba_ = calibration_proba
        self.calibrators_ = {key: fit_one(proba) for key, proba in calibration_proba.items()}

    ## Predict ----------------
    def forest_proba(self, X: pd.DataFrame) -> pd.DataFrame:
        """
        The forest's own probabilities, before calibration and overrides. Samples with every block get the forest's
        ordinary prediction; the others get the averaged one.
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

    def calibrated_proba(self, X: pd.DataFrame) -> pd.DataFrame:
        """Forest probabilities after calibration, before the overrides. Equal to `forest_proba()` if `calibrate` is off"""
        proba = self.forest_proba(X)
        if not self.calibrate:
            return proba

        if "shared" in self.calibrators_:
            return apply_calibrator(self.calibrators_["shared"], proba)

        _, block_is_missing = self.transform_features(X)
        complete = pd.Series(~block_is_missing.any(axis=1), index=X.index)
        parts = []
        if complete.any():
            parts.append(apply_calibrator(self.calibrators_["complete"], proba[complete]))
        if (~complete).any():
            parts.append(apply_calibrator(self.calibrators_["missing"], proba[~complete]))
        return pd.concat(parts).loc[X.index]

    def predict_proba(self, X: pd.DataFrame) -> pd.DataFrame:
        """
        Returns
        -------
        pandas DataFrame of shape (n_samples, n_classes)
            Probability per sample (row) and class (column): forest probabilities, calibrated, then the fusion override
            and the sex filter
        """
        check_is_fitted(self, "model_")
        return apply_overrides(self.calibrated_proba(X), X, self.fusion_overrides_, self.sex_filter)

    def predict(self, X: pd.DataFrame) -> pd.Series:
        """Class with the highest probability, per sample"""
        return self.predict_proba(X).idxmax(axis=1)


## Two forests ================================
class TwoModelRandomForest(ClassifierMixin, BaseEstimator):
    """
    A DNA-only forest for samples without RNA, and a DNA+RNA forest for samples with RNA

    The DNA-only forest is trained on all samples, the DNA+RNA forest on the samples with RNA only. Each calibrates
    itself, so this matches pycuppa's separate DNA and RNA calibrators.

    The DNA+RNA forest only knows the cancer types that have RNA samples in training: a sample with RNA of a type
    whose training samples are all DNA-only would get 0 for its own type. `rna_mix` decides how samples with RNA are
    scored:

    - "none": the DNA+RNA forest alone (types it never saw get 0)
    - "smooth": per type c, w_c x DNA+RNA forest + (1 - w_c) x DNA-only forest, with w_c = n_c / (n_c + rna_mix_k)
      and n_c the type's RNA samples in training, then rescaled to sum to 1. A type without RNA samples is scored by
      the DNA-only forest alone, a type with many by the DNA+RNA forest
    - "switch": the same with w_c = 1 if n_c >= rna_mix_k, else 0

    With "smooth" or "switch", each forest's probabilities are calibrated by its own calibrators first, then mixed,
    then the overrides apply. (Calibrating after the mix doesn't work: that calibrator could only learn from samples
    with RNA, so it would leave out exactly the types the mix is for, and pushes the others past them.)

    Parameters
    ----------
    dna_builders, rna_builders: lists of SubClassifier, default None
        None means the three DNA and the two RNA sub-classifiers with their default settings.

    model: classifier, default None
        Used for both forests (cloned). None means `default_random_forest()`.

    calibrate, calibration_data, calibration_folds, fusion_overrides_path, sex_filter:
        Passed to both forests, see `CuppaRandomForest`

    rna_mix: "none", "smooth" or "switch", default "none"
        How samples with RNA are scored, see above

    rna_mix_k: float, default 10
        RNA samples at which a type is half DNA+RNA forest ("smooth"), or from which it is all DNA+RNA forest ("switch")

    Attributes
    ----------
    rna_counts_: pandas Series
        Training samples with RNA per class

    rna_weights_: pandas Series
        Weight of the DNA+RNA forest per class, for samples with RNA
    """

    def __init__(
        self,
        dna_builders: Sequence[SubClassifier] | None = None,
        rna_builders: Sequence[SubClassifier] | None = None,
        model: Any = None,
        calibrate: bool = True,
        calibration_data: Literal["oob", "inner_cv"] = "oob",
        calibration_folds: int = 5,
        fusion_overrides_path: str | None = DEFAULT_FUSION_OVERRIDES_PATH,
        sex_filter: bool = True,
        rna_mix: Literal["none", "smooth", "switch"] = "none",
        rna_mix_k: float = 10.0,
    ):
        self.dna_builders = dna_builders
        self.rna_builders = rna_builders
        self.model = model
        self.calibrate = calibrate
        self.calibration_data = calibration_data
        self.calibration_folds = calibration_folds
        self.fusion_overrides_path = fusion_overrides_path
        self.sex_filter = sex_filter
        self.rna_mix = rna_mix
        self.rna_mix_k = rna_mix_k

    def _rna_builders(self) -> list[SubClassifier]:
        return default_rna_builders() if self.rna_builders is None else list(self.rna_builders)

    def _forest(self, builders: list[SubClassifier]) -> CuppaRandomForest:
        return CuppaRandomForest(
            builders=builders, model=self.model, calibrate=self.calibrate, calibration_data=self.calibration_data,
            calibration_folds=self.calibration_folds, fusion_overrides_path=self.fusion_overrides_path,
            sex_filter=self.sex_filter,
        )

    def has_rna(self, X: pd.DataFrame) -> pd.Series:
        """Samples with data for every RNA builder. Like the RNA sub-classifiers, looks at each one's first column"""
        return pd.concat(
            [builder.select_features(X).iloc[:, 0].notna() for builder in self._rna_builders()], axis="columns"
        ).all(axis=1)

    def fit(self, X: pd.DataFrame, y: pd.Series, groups: pd.Series | None = None) -> "TwoModelRandomForest":
        if self.rna_mix not in ("none", "smooth", "switch"):
            raise ValueError("rna_mix must be 'none', 'smooth' or 'switch'")
        if self.rna_mix == "smooth" and not self.rna_mix_k > 0:
            raise ValueError("rna_mix_k must be > 0 for rna_mix='smooth'")

        dna_builders = default_dna_builders() if self.dna_builders is None else list(self.dna_builders)

        self.dna_model_ = self._forest(dna_builders).fit(X, y, groups)

        with_rna = self.has_rna(X)
        self.dna_rna_model_ = self._forest(dna_builders + self._rna_builders())
        self.dna_rna_model_.fit(X[with_rna], y[with_rna], None if groups is None else groups[with_rna])

        self.classes_ = self.dna_model_.classes_
        self.rna_counts_ = y[with_rna].value_counts().reindex(self.classes_, fill_value=0).rename("n_rna_samples")
        self.rna_weights_ = self._mix_weights(self.rna_counts_)
        return self

    def _mix_weights(self, rna_counts: pd.Series) -> pd.Series:
        if self.rna_mix == "smooth":
            weights = rna_counts / (rna_counts + self.rna_mix_k)
        elif self.rna_mix == "switch":
            weights = (rna_counts >= self.rna_mix_k).astype(float)
        else:
            weights = (rna_counts > 0).astype(float)  ## what "none" amounts to
        return weights.astype(float).rename("dna_rna_weight")

    def _mix(self, dna_proba: pd.DataFrame, dna_rna_proba: pd.DataFrame) -> pd.DataFrame:
        """Per class, the weighted mix of the two forests' probabilities, rescaled to sum to 1 per sample"""
        dna_rna_proba = dna_rna_proba.reindex(columns=self.classes_, fill_value=0.0)
        mixed = dna_rna_proba * self.rna_weights_ + dna_proba[self.classes_] * (1 - self.rna_weights_)
        return mixed.div(mixed.sum(axis=1), axis=0)

    def predict_proba(self, X: pd.DataFrame) -> pd.DataFrame:
        """
        Returns
        -------
        pandas DataFrame of shape (n_samples, n_classes)
            From the DNA-only forest for samples without RNA. For samples with RNA: from the DNA+RNA forest
            (rna_mix="none", classes it never saw get 0), or from the mix of both forests' calibrated probabilities,
            then the overrides
        """
        check_is_fitted(self, "dna_model_")
        with_rna = self.has_rna(X)
        parts = []
        if (~with_rna).any():
            parts.append(self.dna_model_.predict_proba(X[~with_rna]))
        if with_rna.any():
            X_rna = X[with_rna]
            if self.rna_mix == "none":
                parts.append(self.dna_rna_model_.predict_proba(X_rna).reindex(columns=self.classes_, fill_value=0.0))
            else:
                mixed = self._mix(self.dna_model_.calibrated_proba(X_rna), self.dna_rna_model_.calibrated_proba(X_rna))
                parts.append(apply_overrides(mixed, X_rna, self.dna_model_.fusion_overrides_, self.sex_filter))
        return pd.concat(parts).loc[X.index]

    def predict(self, X: pd.DataFrame) -> pd.Series:
        """Class with the highest probability, per sample"""
        return self.predict_proba(X).idxmax(axis=1)
