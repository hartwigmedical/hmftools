from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from sklearn.base import clone
from sklearn.ensemble import RandomForestClassifier
from sklearn.exceptions import NotFittedError
from sklearn.model_selection import StratifiedKFold, cross_val_predict

from cuppapy.classifier.random_forest import (
    MISSING_PLACEHOLDER,
    CuppaRandomForest,
    TwoModelRandomForest,
    default_dna_builders,
)
from cuppapy.classifier.sub_classifiers import AltSjClassifier, GeneExpClassifier, GenPosClassifier
from tests.synthetic_data import CLASSES


def has_rna(X: pd.DataFrame) -> pd.Series:
    return X.filter(regex="^gene_exp").notna().all(axis=1)


def small_forest(**kwargs) -> RandomForestClassifier:
    return RandomForestClassifier(n_estimators=kwargs.pop("n_estimators", 15), random_state=0, n_jobs=1, **kwargs)


@pytest.fixture(scope="module")
def fitted(synthetic_data) -> CuppaRandomForest:
    X, y = synthetic_data
    return CuppaRandomForest(model=small_forest()).fit(X, y)


@pytest.fixture(scope="module")
def averaging_forest(synthetic_data) -> CuppaRandomForest:
    """
    A forest that splits on RNA often, for the averaging tests. On the synthetic data the DNA features alone separate
    the classes, so the default forest never reaches an RNA split and those tests would pass trivially. Here 6 of the
    9 features are RNA, and each split considers one randomly drawn feature.
    """
    X, y = synthetic_data
    builders = [GenPosClassifier(), GeneExpClassifier(), AltSjClassifier()]
    return CuppaRandomForest(builders=builders, model=small_forest(n_estimators=25, max_features=1)).fit(X, y)


@pytest.fixture(scope="module")
def model_input(synthetic_data, averaging_forest) -> tuple[np.ndarray, np.ndarray]:
    """The averaging forest's input for the training samples (placeholder where RNA is missing), and which samples
    miss RNA"""
    X, _ = synthetic_data
    features, block_is_missing = averaging_forest.transform_features(X)
    return features.fillna(MISSING_PLACEHOLDER).to_numpy(), block_is_missing.any(axis=1)


def rna_feature_mask(fitted: CuppaRandomForest) -> np.ndarray:
    return np.isin(fitted.feature_block_, fitted.optional_blocks_)


## Reference implementation: one sample at a time, recursive, counts by walking each sample by hand ================
def visit_counts(tree, X_rows: np.ndarray) -> np.ndarray:
    counts = np.zeros(tree.node_count)
    for x in X_rows:
        node = 0
        while True:
            counts[node] += 1
            if tree.children_left[node] == -1:
                break
            node = tree.children_left[node] if x[tree.feature[node]] <= tree.threshold[node] else tree.children_right[node]
    return counts


def reference_tree_proba(tree, x: np.ndarray, feature_is_missing: np.ndarray, counts: np.ndarray, node: int = 0) -> np.ndarray:
    left, right = tree.children_left[node], tree.children_right[node]
    if left == -1:
        return tree.value[node, 0] / tree.value[node, 0].sum()
    if feature_is_missing[tree.feature[node]]:
        total = counts[left] + counts[right]
        frac = counts[left] / total if total > 0 else tree.weighted_n_node_samples[left] / tree.weighted_n_node_samples[node]
        return (frac * reference_tree_proba(tree, x, feature_is_missing, counts, left)
                + (1 - frac) * reference_tree_proba(tree, x, feature_is_missing, counts, right))
    child = left if x[tree.feature[node]] <= tree.threshold[node] else right
    return reference_tree_proba(tree, x, feature_is_missing, counts, child)


## Tests ================================
def test_averaging_forest_splits_on_rna(averaging_forest):
    ## Otherwise the averaging tests below would pass trivially. Splits on RNA values themselves are needed, not only
    ## the placeholder split that separates samples with and without RNA. That one sits halfway between -1 and the
    ## smallest real value (RNA features are in [0, 1]), so below 0; splits on real values sit at 0 or above
    rna = rna_feature_mask(averaging_forest)
    trees = [e.tree_ for e in averaging_forest.model_.estimators_]
    n_rna_splits = sum((np.isin(t.feature, np.flatnonzero(rna)) & (t.threshold >= 0)).sum() for t in trees)
    assert rna.any() and n_rna_splits >= 10


def test_optional_blocks_are_the_rna_builders(fitted):
    assert [type(fitted.builders_[i]).__name__ for i in fitted.optional_blocks_] == ["GeneExpClassifier", "AltSjClassifier"]


def test_predict_proba_is_a_probability_table(synthetic_data, fitted):
    X, _ = synthetic_data
    proba = fitted.predict_proba(X)
    assert list(proba.index) == list(X.index)
    assert list(proba.columns) == CLASSES
    assert (proba.to_numpy() >= 0).all()
    np.testing.assert_allclose(proba.sum(axis=1), 1.0)


def test_samples_with_rna_get_the_ordinary_forest_prediction(synthetic_data, averaging_forest, model_input):
    X, _ = synthetic_data
    X_model, missing_rna = model_input
    proba = averaging_forest.predict_proba(X)
    np.testing.assert_array_equal(proba.to_numpy()[~missing_rna], averaging_forest.model_.predict_proba(X_model[~missing_rna]))


def test_averaging_with_nothing_missing_equals_the_forest(averaging_forest, model_input):
    X_model, _ = model_input
    no_missing = np.zeros(X_model.shape[1], dtype=bool)
    np.testing.assert_allclose(averaging_forest.averaged_proba(X_model, no_missing), averaging_forest.model_.predict_proba(X_model))


def test_samples_without_rna_match_the_reference(synthetic_data, averaging_forest, model_input):
    X, _ = synthetic_data
    X_model, missing_rna = model_input
    rna = rna_feature_mask(averaging_forest)

    proba = averaging_forest.predict_proba(X).to_numpy()[missing_rna]

    expected = np.zeros_like(proba)
    for tree_estimator in averaging_forest.model_.estimators_:
        tree = tree_estimator.tree_
        counts = visit_counts(tree, X_model[~missing_rna])  ## training samples that have RNA
        expected += np.array([reference_tree_proba(tree, x, rna, counts) for x in X_model[missing_rna]])
    expected /= len(averaging_forest.model_.estimators_)

    np.testing.assert_allclose(proba, expected, rtol=0, atol=1e-12)


def test_prediction_without_rna_ignores_rna_values(averaging_forest, model_input):
    X_model, missing_rna = model_input
    rna = rna_feature_mask(averaging_forest)

    X_a = X_model[missing_rna].copy()
    X_b = X_a.copy()
    X_b[:, rna] = np.random.default_rng(0).uniform(0, 1, size=(X_b.shape[0], rna.sum()))

    np.testing.assert_array_equal(averaging_forest.averaged_proba(X_a, rna), averaging_forest.averaged_proba(X_b, rna))


def test_learns_the_synthetic_signal(synthetic_data, fitted):
    X, y = synthetic_data
    predicted = fitted.predict(X)
    for group in [has_rna(X), ~has_rna(X)]:
        assert (predicted[group] == y[group]).mean() > 0.9


def test_placeholder_must_be_below_observed_values(synthetic_data):
    class NegativeRnaBuilder(GeneExpClassifier):
        """Raw gene_exp columns minus 1000, so that observed values fall below the placeholder"""
        def _fit_features(self, X, y):
            self.fitted_ = True
            return self._transform_features(X), y

        def _transform_features(self, X):
            return X.dropna() - 1000

    X, y = synthetic_data
    with pytest.raises(ValueError, match="MISSING_PLACEHOLDER"):
        CuppaRandomForest(builders=default_dna_builders() + [NegativeRnaBuilder()], model=small_forest()).fit(X, y)


def test_missing_a_block_that_training_always_had_raises(synthetic_data):
    X, y = synthetic_data
    with_rna = has_rna(X)
    clf = CuppaRandomForest(model=small_forest()).fit(X[with_rna], y[with_rna])
    with pytest.raises(ValueError, match="every training sample had"):
        clf.predict_proba(X[~with_rna])


def test_two_model_forest_routes_by_rna(synthetic_data):
    X, y = synthetic_data
    clf = TwoModelRandomForest(model=small_forest()).fit(X, y)
    proba = clf.predict_proba(X)
    with_rna = has_rna(X)

    assert list(proba.index) == list(X.index)
    assert list(proba.columns) == CLASSES
    np.testing.assert_allclose(proba.sum(axis=1), 1.0)
    pd.testing.assert_frame_equal(proba[~with_rna], clf.dna_model_.predict_proba(X[~with_rna]))
    pd.testing.assert_frame_equal(proba[with_rna], clf.dna_rna_model_.predict_proba(X[with_rna]))

    ## The DNA+RNA forest was trained on samples with RNA only, so it has no optional blocks
    assert clf.dna_rna_model_.optional_blocks_.size == 0
    assert len(clf.dna_model_.builders_) == 3


@pytest.mark.parametrize("cls", [CuppaRandomForest, TwoModelRandomForest])
def test_clone_keeps_parameters_and_drops_fitted_state(cls, synthetic_data):
    X, y = synthetic_data
    clf = cls(model=small_forest()).fit(X, y)
    cloned = clone(clf)
    assert cloned.get_params()["model"].get_params() == small_forest().get_params()
    assert not hasattr(cloned, "classes_")


@pytest.mark.parametrize("cls", [CuppaRandomForest, TwoModelRandomForest])
def test_predict_before_fit_raises(cls, synthetic_data):
    X, _ = synthetic_data
    with pytest.raises(NotFittedError):
        cls().predict_proba(X)


def test_model_parameter_is_cloned_not_fitted(synthetic_data):
    X, y = synthetic_data
    model = small_forest()
    CuppaRandomForest(model=model).fit(X, y)
    assert not hasattr(model, "estimators_")


@pytest.mark.parametrize("cls", [CuppaRandomForest, TwoModelRandomForest])
def test_out_of_fold_probabilities_with_cross_val_predict(cls, synthetic_data):
    X, y = synthetic_data
    cv = StratifiedKFold(n_splits=3, shuffle=True, random_state=0)
    ## method="predict" uses each fold's predict(), which returns class labels
    predicted = cross_val_predict(cls(model=small_forest(n_estimators=5)), X, y, cv=cv)
    assert len(predicted) == len(y)
    assert set(predicted) <= set(CLASSES)
