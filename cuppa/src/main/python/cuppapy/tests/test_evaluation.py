from __future__ import annotations

import os

import numpy as np
import pandas as pd
import pytest
from sklearn.dummy import DummyClassifier
from sklearn.ensemble import RandomForestClassifier

from cuppapy.classifier.random_forest import CuppaRandomForest
from cuppapy.evaluation.cross_validate import PycuppaBaseline, cross_val_predictions
from cuppapy.evaluation.folds import assign_folds, load_folds, save_folds, select_classes, stable_hash
from cuppapy.evaluation.metrics import (
    by_stratum,
    compare,
    correct_top_k,
    diagnostics,
    expected_calibration_error,
    per_type_differences,
    rna_availability,
    snv_count_bins,
    top1_pan_cancer,
    top1_per_class,
)


## Folds ================================
@pytest.fixture(scope="module")
def cohort() -> tuple[pd.Series, pd.Series]:
    """3 classes with 23, 17 and 11 patients; some patients have 2 samples"""
    rng = np.random.default_rng(0)
    y, groups = [], []
    for cls, n_patients in [("A", 23), ("B", 17), ("C", 11)]:
        for p in range(n_patients):
            for _ in range(rng.choice([1, 2], p=[0.7, 0.3])):
                y.append(cls)
                groups.append(f"{cls}_patient_{p}")
    index = [f"sample_{i}" for i in range(len(y))]
    return pd.Series(y, index=index), pd.Series(groups, index=index)


def test_patients_stay_in_one_fold(cohort):
    y, groups = cohort
    folds = assign_folds(y, groups, n_folds=5)
    assert (folds.groupby(groups).nunique() == 1).all()
    assert sorted(folds.unique()) == [0, 1, 2, 3, 4]
    assert folds.index.equals(y.index)


def test_classes_and_fold_sizes_are_balanced_by_patient(cohort):
    y, groups = cohort
    folds = assign_folds(y, groups, n_folds=5)
    patients = pd.DataFrame({"cls": y, "patient": groups, "fold": folds}).drop_duplicates("patient")

    per_class = patients.groupby(["cls", "fold"]).size().unstack(fill_value=0)
    assert ((per_class.max(axis=1) - per_class.min(axis=1)) <= 1).all()

    overall = patients["fold"].value_counts()
    assert overall.max() - overall.min() <= 1


def test_folds_are_deterministic_and_salt_changes_them(cohort):
    y, groups = cohort
    pd.testing.assert_series_equal(assign_folds(y, groups, 5), assign_folds(y, groups, 5))
    assert not assign_folds(y, groups, 5).equals(assign_folds(y, groups, 5, salt="other"))
    assert stable_hash("x") == stable_hash("x") and stable_hash("x") != stable_hash("x", salt="s")


def test_patient_with_several_classes_goes_with_its_majority_class():
    y = pd.Series(["A", "A", "B", "B"], index=["s1", "s2", "s3", "s4"])
    groups = pd.Series(["p1", "p1", "p1", "p2"], index=y.index)
    folds = assign_folds(y, groups, n_folds=2)
    assert folds["s1"] == folds["s2"] == folds["s3"]


def test_save_and_load_folds(cohort, tmp_path):
    y, groups = cohort
    folds = assign_folds(y, groups, n_folds=5)
    path = tmp_path / "folds.tsv"
    save_folds(folds, path)

    shuffled = y.index[::-1]
    loaded = load_folds(path, samples=shuffled)
    assert list(loaded.index) == list(shuffled)
    pd.testing.assert_series_equal(loaded.loc[folds.index], folds, check_names=False)

    with pytest.raises(ValueError, match="don't match"):
        load_folds(path, samples=y.index[:-1])


def test_select_classes_maps_then_drops_small_classes(cohort):
    y, groups = cohort
    y_new, report = select_classes(y, groups, class_mapping={"B": "BC", "C": "BC"}, min_patients_per_class=25)
    assert set(y_new.unique()) == {"BC"}  ## A has 23 patients, BC 28
    assert report.loc["A", "n_patients"] == 23 and not report.loc["A", "kept"]
    assert report.loc["BC", "n_patients"] == 28 and report.loc["BC", "kept"]


## Cross-validation ================================
class HeldOutChecker(DummyClassifier):
    """Fails if asked to predict a sample it was trained on; records the groups fit() got"""

    def fit(self, X, y, groups=None):
        self.train_index_ = set(X.index)
        self.groups_ = groups
        return super().fit(X, y)

    def predict_proba(self, X):
        assert not self.train_index_ & set(X.index), "predicted a training sample"
        return super().predict_proba(X)


def toy_data(cohort):
    y, groups = cohort
    X = pd.DataFrame({"f": np.arange(len(y), dtype=float)}, index=y.index)
    return X, y, groups, assign_folds(y, groups, n_folds=5)


def test_every_sample_is_predicted_once_by_a_model_that_did_not_see_it(cohort):
    X, y, groups, folds = toy_data(cohort)
    predictions = cross_val_predictions(HeldOutChecker(strategy="prior"), X, y, folds, groups=groups)

    assert predictions.index.equals(y.index)
    assert list(predictions.columns) == ["fold", "true", "A", "B", "C"]
    pd.testing.assert_series_equal(predictions["fold"], folds, check_names=False)
    np.testing.assert_allclose(predictions[["A", "B", "C"]].sum(axis=1), 1.0)


def test_groups_are_passed_to_fit_when_it_accepts_them(cohort):
    X, y, groups, folds = toy_data(cohort)
    seen = []

    class Recorder(HeldOutChecker):
        def fit(self, X, y, groups=None):
            seen.append(groups)
            return super().fit(X, y, groups)

    cross_val_predictions(Recorder(strategy="prior"), X, y, folds, groups=groups)
    assert len(seen) == 5 and all(g is not None and g.index.isin(X.index).all() for g in seen)


def test_class_missing_from_a_training_fold_gets_zero(cohort):
    X, y, groups, folds = toy_data(cohort)
    y = y.copy()
    only_in_fold_0 = folds.index[folds == 0][:2]
    y[only_in_fold_0] = "D"
    predictions = cross_val_predictions(DummyClassifier(strategy="prior"), X, y, folds)
    assert (predictions.loc[folds == 0, "D"] == 0).all()
    assert (predictions.loc[folds != 0, "D"] > 0).all()


def test_missing_predictions_raise(cohort):
    X, y, groups, folds = toy_data(cohort)

    class DropsASample(DummyClassifier):
        def predict_proba(self, X):
            return pd.DataFrame(super().predict_proba(X), index=X.index, columns=self.classes_).iloc[1:]

    with pytest.raises(ValueError, match="no probabilities"):
        cross_val_predictions(DropsASample(strategy="prior"), X, y, folds)


def test_runs_the_random_forest(synthetic_data):
    X, y = synthetic_data
    groups = pd.Series(X.index, index=X.index)
    folds = assign_folds(y, groups, n_folds=3)
    model = CuppaRandomForest(model=RandomForestClassifier(n_estimators=10, random_state=0, n_jobs=1), sex_filter=False)
    predictions = cross_val_predictions(model, X, y, folds, groups=groups)
    assert predictions.index.equals(y.index)
    np.testing.assert_allclose(predictions[sorted(y.unique())].sum(axis=1), 1.0)


## Metrics, on a hand-built table ================================
def hand_built(rows: list[tuple[int, str, str]], classes=("A", "B", "C"), p_top: float = 0.7) -> pd.DataFrame:
    """rows of (fold, true, predicted): the predicted class gets p_top, the others share the rest"""
    records = []
    for fold, true, pred in rows:
        rest = (1 - p_top) / (len(classes) - 1)
        records.append({"fold": fold, "true": true, **{c: (p_top if c == pred else rest) for c in classes}})
    return pd.DataFrame(records, index=[f"s{i}" for i in range(len(rows))])


REFERENCE_ROWS = [
    (0, "A", "A"), (0, "A", "B"), (0, "B", "B"), (0, "C", "C"),  ## fold 0: 3/4
    (1, "A", "A"), (1, "B", "A"), (1, "B", "C"), (1, "C", "C"),  ## fold 1: 2/4
]


def test_luans_metric_pan_cancer():
    result = top1_pan_cancer(hand_built(REFERENCE_ROWS))
    assert result["mean_top1"] == pytest.approx(0.625)
    assert result["sd_across_folds"] == pytest.approx(np.std([0.75, 0.5], ddof=1))
    assert result["n_folds"] == 2


def test_luans_metric_per_class_averages_the_folds():
    result = top1_per_class(hand_built(REFERENCE_ROWS))
    ## A: 1/2 in fold 0, 1/1 in fold 1. B: 1/1, 0/2. C: 1/1, 1/1
    assert result.loc["A", "mean_top1"] == pytest.approx(0.75)
    assert result.loc["B", "mean_top1"] == pytest.approx(0.5)
    assert result.loc["C", "mean_top1"] == pytest.approx(1.0)
    assert result.loc["A", "n_samples"] == 3 and result.loc["A", "n_folds"] == 2


def test_compare_against_the_bar():
    reference = hand_built(REFERENCE_ROWS)
    candidate = hand_built([(f, t, t) for f, t, _ in REFERENCE_ROWS])  ## all correct

    better = compare(reference, candidate)
    assert better["pan_cancer_points"] == pytest.approx(37.5)
    assert better["types_up_low"] == 2 and better["types_down_low"] == 0  ## A +25, B +50, C 0
    assert better["clears_low_end"] and better["clears_high_end"]
    assert not better["worse_low_end"]

    worse = compare(candidate, reference)
    assert worse["worse_low_end"] and not worse["clears_low_end"]
    assert worse["types_down_high"] == 2


def test_compare_counts_types_when_pan_cancer_does_not_clear():
    reference = hand_built(REFERENCE_ROWS)
    candidate = hand_built([(f, t, t) for f, t, _ in REFERENCE_ROWS])
    ## Pan-cancer can't clear a 100-point threshold, so only the per-type rule can
    result = compare(reference, candidate, pan_cancer_points=(100, 100), min_types=2)
    assert result["clears_low_end"] and result["clears_high_end"]
    result = compare(reference, candidate, pan_cancer_points=(100, 100), min_types=3)
    assert not result["clears_low_end"]


def test_compare_needs_the_same_samples_and_folds():
    reference = hand_built(REFERENCE_ROWS)
    shifted = reference.copy()
    shifted["fold"] = 1 - shifted["fold"]
    with pytest.raises(ValueError, match="same folds"):
        compare(reference, shifted)


def test_per_type_differences():
    reference = hand_built(REFERENCE_ROWS)
    candidate = hand_built([(f, t, t) for f, t, _ in REFERENCE_ROWS])
    diff = per_type_differences(reference, candidate)
    assert diff.loc["B", "points"] == pytest.approx(50) and diff.loc["C", "points"] == pytest.approx(0)


def test_top_k_and_calibration_error():
    predictions = hand_built([(0, "A", "A"), (0, "A", "B")], p_top=0.9)
    assert list(correct_top_k(predictions, 1)) == [True, False]
    assert list(correct_top_k(predictions, 3)) == [True, True]
    ## Both at confidence 0.9, one right: accuracy 0.5, so the gap is 0.4
    assert expected_calibration_error(predictions) == pytest.approx(0.4)

    result = diagnostics(predictions, high_confidence=0.85)
    assert result["coverage_at_high_confidence"] == 1.0 and result["accuracy_at_high_confidence"] == 0.5


def test_by_stratum():
    predictions = hand_built(REFERENCE_ROWS)
    strata = pd.Series(["x", "x", "y", "y", "x", "x", "y", "y"], index=predictions.index)
    result = by_stratum(predictions, strata, metric=lambda p: pd.Series({"top1": correct_top_k(p, 1).mean()}))
    ## x: s0 right, s1 wrong, s4 right, s5 wrong. y: s2 right, s3 right, s6 wrong, s7 right
    assert result.loc["x", "top1"] == pytest.approx(0.5)
    assert result.loc["y", "top1"] == pytest.approx(0.75)


def test_strata_helpers(synthetic_data):
    X, _ = synthetic_data
    rna = rna_availability(X)
    assert set(rna.unique()) == {"with RNA", "DNA only"}
    assert (rna == "DNA only").sum() == X.filter(regex="^gene_exp").iloc[:, 0].isna().sum()

    X_snv = pd.DataFrame({"event.tmb.snv_count": [10, 1_000, 25_000]}, index=["a", "b", "c"])
    assert list(snv_count_bins(X_snv)) == ["0-1,000", "1,000-5,000", "20,000+"]


## Current CUPPA ================================
@pytest.fixture(scope="module")
def mock_training_data() -> tuple[pd.DataFrame, pd.Series]:
    constants = pytest.importorskip("cuppa.constants")
    training_dir = os.path.join(constants.MOCK_DATA_DIR, "training_data")
    X = pd.read_table(os.path.join(training_dir, "features.tsv.gz"), index_col=0)
    y = pd.read_table(os.path.join(training_dir, "metadata.tsv"), index_col=0)["CancerSubtype"]
    return X, y


def test_pycuppa_baseline_gives_one_probability_row_per_sample(mock_training_data):
    X, y = mock_training_data
    ## The production overrides target real class names, which the mock classes ("AML", ...) don't have, and pycuppa's
    ## overrider crashes on that. Its own tests use the mock overrides file
    constants = pytest.importorskip("cuppa.constants")
    overrides_path = os.path.join(constants.MOCK_DATA_DIR, "training_data", "fusion_overrides.tsv")
    baseline = PycuppaBaseline(fusion_overrides_path=overrides_path).fit(X, y)
    proba = baseline.predict_proba(X)

    assert proba.index.equals(X.index)
    assert list(proba.columns) == sorted(y.unique())
    assert not proba.isna().any().any()
    np.testing.assert_allclose(proba.sum(axis=1), 1.0)
    ## In-sample, so it should mostly be right: a sanity check that rows and samples line up
    assert (proba.idxmax(axis=1) == y).mean() > 0.9
