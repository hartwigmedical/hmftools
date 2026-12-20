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
from cuppapy.constants import SEX_FEATURE_NAME
from tests.synthetic_data import CLASSES

## Independent of the implementation's out-of-bag lookup (which uses _generate_unsampled_indices): the in-bag draw
from sklearn.ensemble._forest import _generate_sample_indices, _get_n_samples_bootstrap


def has_rna(X: pd.DataFrame) -> pd.Series:
    return X.filter(regex="^gene_exp").notna().all(axis=1)


def small_forest(**kwargs) -> RandomForestClassifier:
    return RandomForestClassifier(n_estimators=kwargs.pop("n_estimators", 15), random_state=0, n_jobs=1, **kwargs)


@pytest.fixture(scope="module")
def fitted(synthetic_data) -> CuppaRandomForest:
    X, y = synthetic_data
    return CuppaRandomForest(model=small_forest(), sex_filter=False).fit(X, y)


@pytest.fixture(scope="module")
def averaging_forest(synthetic_data) -> CuppaRandomForest:
    """
    A forest that splits on RNA often, for the averaging tests. On the synthetic data the DNA features alone separate
    the classes, so the default forest never reaches an RNA split and those tests would pass trivially. Here 6 of the
    9 features are RNA, and each split considers one randomly drawn feature.
    """
    X, y = synthetic_data
    builders = [GenPosClassifier(), GeneExpClassifier(), AltSjClassifier()]
    return CuppaRandomForest(builders=builders, model=small_forest(n_estimators=25, max_features=1), sex_filter=False).fit(X, y)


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
    proba = averaging_forest.forest_proba(X)
    np.testing.assert_array_equal(proba.to_numpy()[~missing_rna], averaging_forest.model_.predict_proba(X_model[~missing_rna]))


def test_averaging_with_nothing_missing_equals_the_forest(averaging_forest, model_input):
    X_model, _ = model_input
    no_missing = np.zeros(X_model.shape[1], dtype=bool)
    np.testing.assert_allclose(averaging_forest.averaged_proba(X_model, no_missing), averaging_forest.model_.predict_proba(X_model))


def test_samples_without_rna_match_the_reference(synthetic_data, averaging_forest, model_input):
    X, _ = synthetic_data
    X_model, missing_rna = model_input
    rna = rna_feature_mask(averaging_forest)

    proba = averaging_forest.forest_proba(X).to_numpy()[missing_rna]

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
        CuppaRandomForest(builders=default_dna_builders() + [NegativeRnaBuilder()], model=small_forest(), sex_filter=False).fit(X, y)


def test_missing_a_block_that_training_always_had_raises(synthetic_data):
    X, y = synthetic_data
    with_rna = has_rna(X)
    clf = CuppaRandomForest(model=small_forest(), sex_filter=False).fit(X[with_rna], y[with_rna])
    with pytest.raises(ValueError, match="every training sample had"):
        clf.predict_proba(X[~with_rna])


def test_two_model_forest_routes_by_rna(synthetic_data):
    X, y = synthetic_data
    clf = TwoModelRandomForest(model=small_forest(), sex_filter=False).fit(X, y)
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
    clf = cls(model=small_forest(), sex_filter=False).fit(X, y)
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
    CuppaRandomForest(model=model, sex_filter=False).fit(X, y)
    assert not hasattr(model, "estimators_")


@pytest.mark.parametrize("cls", [CuppaRandomForest, TwoModelRandomForest])
def test_out_of_fold_probabilities_with_cross_val_predict(cls, synthetic_data):
    X, y = synthetic_data
    cv = StratifiedKFold(n_splits=3, shuffle=True, random_state=0)
    ## method="predict" uses each fold's predict(), which returns class labels
    predicted = cross_val_predict(cls(model=small_forest(n_estimators=5), sex_filter=False), X, y, cv=cv)
    assert len(predicted) == len(y)
    assert set(predicted) <= set(CLASSES)


## Calibration ================================
@pytest.fixture(scope="module")
def calibrated_forest(synthetic_data) -> CuppaRandomForest:
    """The averaging forest's setup (splits on RNA often), with out-of-bag calibration on and the overrides off"""
    X, y = synthetic_data
    builders = [GenPosClassifier(), GeneExpClassifier(), AltSjClassifier()]
    return CuppaRandomForest(
        builders=builders, model=small_forest(n_estimators=25, max_features=1), calibrate=True,
        calibration_data="oob", fusion_overrides_path=None, sex_filter=False,
    ).fit(X, y)


def test_oob_probabilities_match_the_reference(synthetic_data, calibrated_forest):
    ## Per sample: average only the trees whose bootstrap draw didn't include it. "complete": the ordinary tree
    ## prediction, for samples with RNA. "missing" calibrator: the RNA-averaged prediction, for all samples
    X, _ = synthetic_data
    features, block_is_missing = calibrated_forest.transform_features(X)
    X_model = features.fillna(MISSING_PLACEHOLDER).to_numpy()
    missing_rna = block_is_missing.any(axis=1)
    rna = rna_feature_mask(calibrated_forest)

    n = len(X)
    n_bootstrap = _get_n_samples_bootstrap(n, calibrated_forest.model_.max_samples)
    sum_complete, n_complete = np.zeros((n, len(CLASSES))), np.zeros(n)
    sum_averaged, n_averaged = np.zeros((n, len(CLASSES))), np.zeros(n)
    for tree_estimator in calibrated_forest.model_.estimators_:
        in_bag = np.zeros(n, dtype=bool)
        in_bag[_generate_sample_indices(tree_estimator.random_state, n, n_bootstrap)] = True
        tree = tree_estimator.tree_
        counts = visit_counts(tree, X_model[~missing_rna])
        for i in np.flatnonzero(~in_bag):
            sum_averaged[i] += reference_tree_proba(tree, X_model[i], rna, counts)
            n_averaged[i] += 1
            if not missing_rna[i]:
                sum_complete[i] += reference_tree_proba(tree, X_model[i], np.zeros_like(rna), counts)
                n_complete[i] += 1

    used = calibrated_forest.calibration_proba_
    complete_rows = np.flatnonzero(~missing_rna & (n_complete > 0))
    np.testing.assert_allclose(
        used["complete"].loc[X.index[complete_rows]].to_numpy(), sum_complete[complete_rows] / n_complete[complete_rows, None],
        rtol=0, atol=1e-12,
    )
    averaged_rows = np.flatnonzero(n_averaged > 0)
    np.testing.assert_allclose(
        used["missing"].loc[X.index[averaged_rows]].to_numpy(), sum_averaged[averaged_rows] / n_averaged[averaged_rows, None],
        rtol=0, atol=1e-12,
    )
    ## The "missing" calibrator learns from every sample, not only those without RNA
    assert len(used["missing"].dropna()) > (missing_rna).sum()


def test_calibrators_by_rna_are_used_by_rna_availability(synthetic_data, calibrated_forest):
    from cuppapy.classifier.random_forest import apply_calibrator

    X, _ = synthetic_data
    assert set(calibrated_forest.calibrators_) == {"complete", "missing"}

    raw = calibrated_forest.forest_proba(X)
    calibrated = calibrated_forest.calibrated_proba(X)
    with_rna = has_rna(X)
    pd.testing.assert_frame_equal(calibrated[with_rna], apply_calibrator(calibrated_forest.calibrators_["complete"], raw[with_rna]))
    pd.testing.assert_frame_equal(calibrated[~with_rna], apply_calibrator(calibrated_forest.calibrators_["missing"], raw[~with_rna]))
    np.testing.assert_allclose(calibrated.sum(axis=1), 1.0)


def test_shared_calibrator_uses_each_samples_own_prediction(synthetic_data):
    X, y = synthetic_data
    builders = [GenPosClassifier(), GeneExpClassifier(), AltSjClassifier()]
    clf = CuppaRandomForest(
        builders=builders, model=small_forest(n_estimators=25, max_features=1), calibrators="shared",
        fusion_overrides_path=None, sex_filter=False,
    ).fit(X, y)
    assert set(clf.calibrators_) == {"shared"}

    ## Same held-out probabilities as by_rna, picked per sample
    by_rna = CuppaRandomForest(**{**clf.get_params(deep=False), "calibrators": "by_rna"}).fit(X, y).calibration_proba_
    with_rna = has_rna(X)
    shared = clf.calibration_proba_["shared"]
    pd.testing.assert_frame_equal(shared[with_rna], by_rna["complete"].loc[shared.index[with_rna]])
    pd.testing.assert_frame_equal(shared[~with_rna], by_rna["missing"][~with_rna])


def test_inner_cv_calibration_holds_out_every_sample_once(synthetic_data):
    X, y = synthetic_data
    groups = pd.Series(X.index, index=X.index)  ## one sample per patient
    builders = [GenPosClassifier(), GeneExpClassifier(), AltSjClassifier()]
    clf = CuppaRandomForest(
        builders=builders, model=small_forest(n_estimators=10, max_features=1), calibration_data="inner_cv",
        calibration_folds=3, fusion_overrides_path=None, sex_filter=False,
    ).fit(X, y, groups=groups)

    with_rna = has_rna(X)
    assert not clf.calibration_proba_["missing"].isna().any().any()
    assert not clf.calibration_proba_["complete"].isna().any().any()
    assert list(clf.calibration_proba_["complete"].index) == list(X.index[with_rna])
    np.testing.assert_allclose(clf.calibration_proba_["missing"].sum(axis=1), 1.0)

    proba = clf.predict_proba(X)
    np.testing.assert_allclose(proba.sum(axis=1), 1.0)


def test_inner_cv_differs_from_the_final_forest_in_sample(synthetic_data):
    ## Held out for real: the final forest scores its own training samples near 1.0 for the true class, the inner-CV
    ## probabilities don't
    X, y = synthetic_data
    clf = CuppaRandomForest(
        model=small_forest(n_estimators=10), calibration_data="inner_cv", calibration_folds=3,
        fusion_overrides_path=None, sex_filter=False,
    ).fit(X, y)
    with_rna = has_rna(X)
    held_out = clf.calibration_proba_["complete"]
    in_sample = clf.forest_proba(X[with_rna])
    true_prob = lambda P: P.to_numpy()[np.arange(len(P)), np.searchsorted(clf.classes_, y.loc[P.index])]
    assert true_prob(held_out).mean() < true_prob(in_sample).mean()


def test_calibration_and_overrides_off_equals_the_forest(synthetic_data):
    X, y = synthetic_data
    clf = CuppaRandomForest(model=small_forest(), calibrate=False, fusion_overrides_path=None, sex_filter=False).fit(X, y)
    pd.testing.assert_frame_equal(clf.predict_proba(X), clf.forest_proba(X))


def test_unknown_options_raise(synthetic_data):
    X, y = synthetic_data
    with pytest.raises(ValueError, match="calibration_data"):
        CuppaRandomForest(model=small_forest(), calibration_data="bogus", sex_filter=False).fit(X, y)
    with pytest.raises(ValueError, match="calibrators"):
        CuppaRandomForest(model=small_forest(), calibrators="bogus", sex_filter=False).fit(X, y)


def test_oob_calibration_needs_bootstrap(synthetic_data):
    X, y = synthetic_data
    with pytest.raises(ValueError, match="bootstrap"):
        CuppaRandomForest(model=small_forest(bootstrap=False), sex_filter=False).fit(X, y)


## Overrides ================================
def test_sex_filter_zeroes_classes_of_the_other_sex(synthetic_data):
    X, y = synthetic_data
    X = X.copy()
    y = y.replace({"C": "Prostate"})
    ## 1 = male, as in the real features. Prostate samples are male; the others random
    X[SEX_FEATURE_NAME] = np.where(y == "Prostate", 1.0, (np.random.default_rng(0).random(len(X)) < 0.5).astype(float))

    clf = CuppaRandomForest(model=small_forest(), calibrate=False, fusion_overrides_path=None, sex_filter=True).fit(X, y)
    proba = clf.predict_proba(X)
    raw = clf.forest_proba(X)
    female = X[SEX_FEATURE_NAME] == 0

    assert (proba.loc[female, "Prostate"] == 0).all()
    assert (raw.loc[female, "Prostate"] > 0).any()  ## otherwise the test shows nothing
    pd.testing.assert_frame_equal(proba[~female], raw[~female])
    expected_female = raw[female].assign(Prostate=0.0)
    pd.testing.assert_frame_equal(proba[female], expected_female.div(expected_female.sum(axis=1), axis=0))


def test_sex_filter_keeps_conflicting_samples_unfiltered_and_warns(synthetic_data, caplog):
    ## A forest can give a class exactly 1.0. A female sample at 100% prostate would be all zeros after the filter
    X, y = synthetic_data
    X = X.copy()
    y = y.replace({"C": "Prostate"})
    X[SEX_FEATURE_NAME] = np.where(y == "Prostate", 1.0, 0.0)

    clf = CuppaRandomForest(model=small_forest(), calibrate=False, fusion_overrides_path=None, sex_filter=True).fit(X, y)

    ## At prediction time, call some of the prostate samples female
    X_test = X.copy()
    relabelled = y.index[y == "Prostate"][:3]
    X_test.loc[relabelled, SEX_FEATURE_NAME] = 0.0
    raw = clf.forest_proba(X_test)
    conflicting = raw.index[(raw["Prostate"] == 1.0) & (X_test[SEX_FEATURE_NAME] == 0)]
    assert len(conflicting) > 0  ## otherwise the test shows nothing

    with caplog.at_level("WARNING", logger="cuppapy.classifier.random_forest"):
        proba = clf.predict_proba(X_test)

    assert np.isfinite(proba.to_numpy()).all()
    pd.testing.assert_frame_equal(proba.loc[conflicting], raw.loc[conflicting])
    assert "Sex filter skipped" in caplog.text and str(conflicting[0]) in caplog.text


def test_sex_filter_needs_the_sex_column(synthetic_data):
    X, y = synthetic_data
    clf = CuppaRandomForest(model=small_forest(), calibrate=False, fusion_overrides_path=None, sex_filter=True).fit(X, y)
    with pytest.raises(ValueError, match=SEX_FEATURE_NAME):
        clf.predict_proba(X)


def test_fusion_override_scales_other_classes(synthetic_data, tmp_path):
    X, y = synthetic_data
    overrides_path = tmp_path / "fusion_overrides.tsv"
    pd.DataFrame({"feat_prefix": ["event.fusion."], "feat_basename": ["f0"], "feat_override_value": [1],
                  "target_class": ["A"]}).to_csv(overrides_path, sep="\t", index=False)

    clf = CuppaRandomForest(model=small_forest(), calibrate=False, fusion_overrides_path=str(overrides_path),
                            sex_filter=False).fit(X, y)
    proba = clf.predict_proba(X)
    raw = clf.forest_proba(X)
    has_fusion = X["event.fusion.f0"] > 0
    assert has_fusion.any() and (~has_fusion).any()

    pd.testing.assert_frame_equal(proba[~has_fusion], raw[~has_fusion])
    expected = raw[has_fusion].mul(pd.Series({"A": 1.0, "B": 0.01, "C": 0.01}), axis=1)
    pd.testing.assert_frame_equal(proba[has_fusion], expected.div(expected.sum(axis=1), axis=0))


def test_fusion_override_skips_target_classes_the_model_does_not_have(synthetic_data, tmp_path, caplog):
    X, y = synthetic_data
    overrides_path = tmp_path / "fusion_overrides.tsv"
    pd.DataFrame({"feat_prefix": ["event.fusion.", "event.fusion."], "feat_basename": ["f0", "f1"],
                  "feat_override_value": [1, 1], "target_class": ["A", "Not a class"]}).to_csv(overrides_path, sep="\t", index=False)

    clf = CuppaRandomForest(model=small_forest(), calibrate=False, fusion_overrides_path=str(overrides_path),
                            sex_filter=False).fit(X, y)
    assert (X["event.fusion.f1"] > 0).any()  ## samples with the unknown-target fusion exist

    with caplog.at_level("WARNING", logger="cuppapy.classifier.random_forest"):
        proba = clf.predict_proba(X)

    assert "Not a class" in caplog.text
    np.testing.assert_allclose(proba.sum(axis=1), 1.0)
    ## The known override still applies
    raw = clf.forest_proba(X)
    only_f0 = (X["event.fusion.f0"] > 0)
    expected = raw[only_f0].mul(pd.Series({"A": 1.0, "B": 0.01, "C": 0.01}), axis=1)
    pd.testing.assert_frame_equal(proba[only_f0], expected.div(expected.sum(axis=1), axis=0))


def test_default_fusion_overrides_file_is_packaged(fitted):
    assert fitted.fusion_overrides_ is not None
    assert {"feat_prefix", "feat_basename", "target_class"} <= set(fitted.fusion_overrides_.columns)
    assert len(fitted.fusion_overrides_) > 50


def test_two_model_forest_passes_its_settings_on(synthetic_data):
    X, y = synthetic_data
    clf = TwoModelRandomForest(model=small_forest(), calibration_data="oob", fusion_overrides_path=None,
                               sex_filter=False).fit(X, y)
    for forest in [clf.dna_model_, clf.dna_rna_model_]:
        assert forest.calibrate and forest.calibration_data == "oob"
        assert forest.fusion_overrides_ is None and not forest.sex_filter
        ## Neither forest has samples missing a block, so each has one calibrator
        assert set(forest.calibrators_) == {"shared"}


## Two forests: mixing for samples with RNA ================================
@pytest.fixture(scope="module")
def no_rna_for_a(synthetic_data) -> tuple[pd.DataFrame, pd.Series, pd.DataFrame]:
    """Synthetic data where every class-A sample is DNA-only, and class-A samples given RNA borrowed from class B"""
    X, y = synthetic_data
    X = X.copy()
    rna_columns = [c for c in X.columns if c.startswith(("gene_exp", "alt_sj"))]
    X.loc[y == "A", rna_columns] = np.nan
    a_with_rna = X[y == "A"].copy()
    donors = X.index[(y == "B") & has_rna(X)]
    a_with_rna[rna_columns] = X.loc[np.resize(donors, len(a_with_rna)), rna_columns].to_numpy()
    return X, y, a_with_rna


def test_rna_mix_weights(no_rna_for_a):
    X, y, _ = no_rna_for_a
    n_rna = has_rna(X).groupby(y).sum()  ## A: 0, B and C: 35
    for rna_mix, k, expected in [
        ("smooth", 10, {"A": 0.0, "B": 35 / 45, "C": 35 / 45}),
        ("switch", 10, {"A": 0.0, "B": 1.0, "C": 1.0}),
        ("switch", 36, {"A": 0.0, "B": 0.0, "C": 0.0}),
        ("none", 10, {"A": 0.0, "B": 1.0, "C": 1.0}),
    ]:
        clf = TwoModelRandomForest(model=small_forest(n_estimators=5), sex_filter=False, fusion_overrides_path=None,
                                   calibrate=False, rna_mix=rna_mix, rna_mix_k=k).fit(X, y)
        assert clf.rna_counts_.to_dict() == n_rna.to_dict()
        assert clf.rna_weights_.to_dict() == pytest.approx(expected)


def test_without_a_mix_a_type_with_no_rna_samples_gets_zero_when_rna_is_present(no_rna_for_a):
    X, y, a_with_rna = no_rna_for_a
    clf = TwoModelRandomForest(model=small_forest(), sex_filter=False, fusion_overrides_path=None).fit(X, y)
    assert "A" not in clf.dna_rna_model_.classes_
    assert (clf.predict_proba(a_with_rna)["A"] == 0).all()
    assert (clf.predict_proba(X[y == "A"])["A"] > 0.5).all()  ## the same samples without RNA: DNA-only forest


@pytest.mark.parametrize("rna_mix", ["smooth", "switch"])
def test_mix_scores_a_type_with_no_rna_samples_by_the_dna_forest(no_rna_for_a, rna_mix):
    X, y, a_with_rna = no_rna_for_a
    clf = TwoModelRandomForest(model=small_forest(), sex_filter=False, fusion_overrides_path=None, calibrate=False,
                               rna_mix=rna_mix).fit(X, y)
    proba = clf.predict_proba(a_with_rna)
    dna = clf.dna_model_.forest_proba(a_with_rna)
    dna_rna = clf.dna_rna_model_.forest_proba(a_with_rna).reindex(columns=CLASSES, fill_value=0.0)

    ## Before rescaling, A comes from the DNA-only forest alone and B, C mostly from the DNA+RNA forest
    w = clf.rna_weights_
    unscaled = dna_rna * w + dna * (1 - w)
    pd.testing.assert_frame_equal(proba, unscaled.div(unscaled.sum(axis=1), axis=0))
    assert w["A"] == 0
    np.testing.assert_allclose(proba.sum(axis=1), 1.0)

    ## Samples without RNA are untouched by the mix
    pd.testing.assert_frame_equal(clf.predict_proba(X[y == "A"]), clf.dna_model_.predict_proba(X[y == "A"]))


def test_mix_with_calibration_and_overrides(no_rna_for_a):
    X, y, a_with_rna = no_rna_for_a
    clf = TwoModelRandomForest(model=small_forest(), sex_filter=False, rna_mix="smooth").fit(X, y)
    proba = clf.predict_proba(pd.concat([X, a_with_rna.set_axis([f"{i}_rna" for i in a_with_rna.index])]))
    np.testing.assert_allclose(proba.sum(axis=1), 1.0)
    assert proba.notna().all().all()

    ## Each forest's calibrated probabilities are mixed: the DNA-only forest's calibrators cover type A
    assert "A" in clf.dna_model_.calibrators_["shared"].calibrators
    dna = clf.dna_model_.calibrated_proba(a_with_rna)
    dna_rna = clf.dna_rna_model_.calibrated_proba(a_with_rna).reindex(columns=CLASSES, fill_value=0.0)
    unscaled = dna_rna * clf.rna_weights_ + dna * (1 - clf.rna_weights_)
    pd.testing.assert_frame_equal(clf.predict_proba(a_with_rna), unscaled.div(unscaled.sum(axis=1), axis=0))
    assert (clf.predict(a_with_rna) == "A").all()


def test_invalid_rna_mix_settings_raise(synthetic_data):
    X, y = synthetic_data
    with pytest.raises(ValueError, match="rna_mix must be"):
        TwoModelRandomForest(model=small_forest(n_estimators=5), rna_mix="blend").fit(X, y)
    with pytest.raises(ValueError, match="rna_mix_k must be > 0"):
        TwoModelRandomForest(model=small_forest(n_estimators=5), rna_mix="smooth", rna_mix_k=0).fit(X, y)
