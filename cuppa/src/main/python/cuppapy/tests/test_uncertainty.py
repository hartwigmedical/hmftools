from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from cuppapy.evaluation.metrics import compare, per_type_differences, top1_by_fold
from cuppapy.evaluation.uncertainty import (
    _bootstrap_weights,
    _layout,
    _permutation_signs,
    fold_paired_test,
    mcnemar_test,
    paired_bootstrap,
    permutation_test,
)


## Helpers ================================
def predictions_from(folds, true, correct, classes) -> pd.DataFrame:
    """Prediction table where each sample's top class is its true class if `correct`, else the next class"""
    records = []
    for fold, cls, ok in zip(folds, true, correct):
        predicted = cls if ok else classes[(classes.index(cls) + 1) % len(classes)]
        records.append({"fold": fold, "true": cls, **{c: (0.7 if c == predicted else 0.3 / (len(classes) - 1)) for c in classes}})
    return pd.DataFrame(records, index=[f"s{i}" for i in range(len(records))])


def random_pair(
    n_per_type: dict[str, int], reference_accuracy: float, candidate_accuracy: float, n_folds: int = 5, seed: int = 1,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Reference and candidate with independent random correctness, folds dealt round-robin per type"""
    rng = np.random.default_rng(seed)
    classes = sorted(n_per_type)
    true = [cls for cls in classes for _ in range(n_per_type[cls])]
    folds = [i % n_folds for cls in classes for i in range(n_per_type[cls])]
    reference = predictions_from(folds, true, rng.random(len(true)) < reference_accuracy, classes)
    candidate = predictions_from(folds, true, rng.random(len(true)) < candidate_accuracy, classes)
    return reference, candidate


@pytest.fixture(scope="module")
def similar_models() -> tuple[pd.DataFrame, pd.DataFrame]:
    return random_pair({"A": 80, "B": 60, "C": 40, "D": 20}, 0.8, 0.8)


@pytest.fixture(scope="module")
def much_better_candidate() -> tuple[pd.DataFrame, pd.DataFrame]:
    return random_pair({"A": 80, "B": 60, "C": 40, "D": 20}, 0.6, 0.95)


## Identical models ================================
def test_identical_models_show_no_difference(similar_models):
    reference, _ = similar_models

    fold_test = fold_paired_test(reference, reference)
    assert fold_test["points"] == 0 and fold_test["p_value_plain"] == 1 and fold_test["p_value_corrected"] == 1

    mcnemar = mcnemar_test(reference, reference)
    assert mcnemar["only_reference_right"] == 0 and mcnemar["only_candidate_right"] == 0 and mcnemar["p_value"] == 1

    bootstrap = paired_bootstrap(reference, reference, n_resamples=200)
    assert bootstrap.pan_cancer["ci_low"] == 0 and bootstrap.pan_cancer["ci_high"] == 0
    assert (bootstrap.bar == 0).all()

    permutation = permutation_test(reference, reference, n_permutations=200)
    assert permutation.pan_cancer["p_value"] == 1 and (permutation.per_type["p_value"] == 1).all()


## The observed difference is Luan's metric ================================
def test_observed_differences_match_compare(similar_models):
    reference, candidate = similar_models
    bar = compare(reference, candidate)
    per_type = per_type_differences(reference, candidate)

    bootstrap = paired_bootstrap(reference, candidate, n_resamples=50)
    permutation = permutation_test(reference, candidate, n_permutations=50)
    fold_test = fold_paired_test(reference, candidate)

    for observed in (bootstrap.pan_cancer["points"], permutation.pan_cancer["points"], fold_test["points"]):
        assert observed == pytest.approx(bar["pan_cancer_points"])
    for table in (bootstrap.per_type, permutation.per_type):
        pd.testing.assert_series_equal(
            table["points"], per_type["points"].reindex(table.index), check_names=False, atol=1e-9
        )


## A clearly better candidate ================================
def test_a_clearly_better_candidate_is_detected(much_better_candidate):
    reference, candidate = much_better_candidate

    fold_test = fold_paired_test(reference, candidate)
    assert fold_test["ci_low_corrected"] > 0 and fold_test["p_value_corrected"] < 0.01

    assert mcnemar_test(reference, candidate)["p_value"] < 1e-6

    bootstrap = paired_bootstrap(reference, candidate, n_resamples=500)
    assert bootstrap.pan_cancer["ci_low"] > 20 and bootstrap.pan_cancer["share_above_zero"] == 1
    assert bootstrap.bar["share_clears_high_end"] == 1 and bootstrap.bar["share_worse_low_end"] == 0

    permutation = permutation_test(reference, candidate, n_permutations=500)
    assert permutation.pan_cancer["p_value"] == pytest.approx(1 / 501)
    assert permutation.per_type.loc["A", "q_value"] < 0.01


## Fold t-test ================================
def test_fold_test_plain_matches_scipy_and_correction_widens_it(similar_models):
    reference, candidate = similar_models
    result = fold_paired_test(reference, candidate)

    expected = stats.ttest_rel(top1_by_fold(candidate), top1_by_fold(reference))
    assert result["p_value_plain"] == pytest.approx(expected.pvalue)

    assert result["p_value_corrected"] >= result["p_value_plain"]
    assert result["ci_low_corrected"] <= result["ci_low_plain"] <= result["points"]
    assert result["ci_high_corrected"] >= result["ci_high_plain"] >= result["points"]
    ## 5 equal folds: variance factor 1/5 + 1/4 instead of 1/5
    plain_width = result["ci_high_plain"] - result["ci_low_plain"]
    corrected_width = result["ci_high_corrected"] - result["ci_low_corrected"]
    assert corrected_width / plain_width == pytest.approx(np.sqrt((1 / 5 + 1 / 4) / (1 / 5)))


## McNemar ================================
def test_mcnemar_counts_and_exact_p_value():
    classes = ["A", "B"]
    folds, true = [0] * 10, ["A"] * 10
    reference = predictions_from(folds, true, [True] * 2 + [False] * 8, classes)
    candidate = predictions_from(folds, true, [True] * 8 + [False] * 2, classes)
    result = mcnemar_test(reference, candidate)
    ## both right: s0-s1. Only candidate right: s2-s7. Both wrong: s8-s9
    assert result["both_right"] == 2 and result["only_candidate_right"] == 6
    assert result["only_reference_right"] == 0 and result["both_wrong"] == 2
    assert result["p_value"] == pytest.approx(2 * 0.5 ** 6)


## Resampling and swapping keep patients whole ================================
def test_bootstrap_draws_whole_patients_within_their_class():
    reference, candidate = random_pair({"A": 12, "B": 8}, 0.7, 0.7, n_folds=2)
    ## Two samples per patient, same class and same fold: s0+s2, s1+s3, s4+s6, ... (patient names start with the class)
    true = reference["true"].to_numpy()
    groups = pd.Series([f"{true[i]}{i // 4}-{i % 2}" for i in range(len(reference))], index=reference.index)
    assert (groups.value_counts() == 2).all()

    layout = _layout(reference, candidate, groups)
    weights = _bootstrap_weights(layout, np.random.default_rng(0), 300)
    for _, members in groups.groupby(groups).groups.items():
        positions = reference.index.get_indexer(members)
        assert (weights[:, positions] == weights[:, positions[:1]]).all()

    ## Per class, the drawn patients add up to the class's number of patients
    patient_weights = pd.DataFrame(weights, columns=groups.to_numpy()).T.groupby(level=0).first()
    patient_class = pd.Series([p[0] for p in patient_weights.index], index=patient_weights.index)
    drawn_per_class = patient_weights.groupby(patient_class).sum()
    for cls, n_patients in patient_class.value_counts().items():
        assert (drawn_per_class.loc[cls] == n_patients).all()

    signs = _permutation_signs(layout, np.random.default_rng(0), 300)
    for _, members in groups.groupby(groups).groups.items():
        positions = reference.index.get_indexer(members)
        assert (signs[:, positions] == signs[:, positions[:1]]).all()


def test_groups_must_cover_every_sample(similar_models):
    reference, candidate = similar_models
    with pytest.raises(ValueError, match="no patient"):
        paired_bootstrap(reference, candidate, groups=pd.Series({"s0": "p0"}), n_resamples=10)


## Seeds ================================
def test_seeded_results_repeat_and_seeds_differ(similar_models):
    reference, candidate = similar_models
    first = paired_bootstrap(reference, candidate, n_resamples=300, seed=3)
    again = paired_bootstrap(reference, candidate, n_resamples=300, seed=3)
    other = paired_bootstrap(reference, candidate, n_resamples=300, seed=4)
    pd.testing.assert_series_equal(first.pan_cancer_resamples, again.pan_cancer_resamples)
    assert not first.pan_cancer_resamples.equals(other.pan_cancer_resamples)

    assert permutation_test(reference, candidate, n_permutations=300, seed=3).pan_cancer.equals(
        permutation_test(reference, candidate, n_permutations=300, seed=3).pan_cancer
    )


## Small types ================================
def test_small_type_gets_a_wider_range():
    reference, candidate = random_pair({"big": 400, "small": 10}, 0.7, 0.7, n_folds=5)
    per_type = paired_bootstrap(reference, candidate, n_resamples=500).per_type
    width = per_type["ci_high"] - per_type["ci_low"]
    assert width["small"] > 2 * width["big"]


def test_compare_counts_only_types_above_the_minimum_size():
    reference, candidate = random_pair({"A": 40, "B": 40, "C": 6, "D": 6}, 0.5, 0.5)
    assert compare(reference, candidate)["types_counted"] == 4
    result = compare(reference, candidate, min_type_samples=10)
    assert result["types_counted"] == 2
    assert result["types_up_low"] + result["types_down_low"] <= 2


def test_bar_fires_by_chance_on_many_small_types_and_the_minimum_size_stops_it():
    ## 20 types of 6 samples, two equally good models: the per-type rule needs 5 types up by more than 5 points
    reference, candidate = random_pair({f"T{i:02d}": 6 for i in range(20)}, 0.7, 0.7, n_folds=3)
    by_chance = permutation_test(reference, candidate, n_permutations=1000).bar_by_chance
    assert by_chance["share_clears_low_end"] > 0.5

    only_pan_cancer = permutation_test(reference, candidate, n_permutations=1000, min_type_samples=100).bar_by_chance
    assert only_pan_cancer["share_clears_low_end"] < by_chance["share_clears_low_end"]


## The bar read on the ranges ================================
def test_bar_by_range_needs_the_whole_range_past_the_threshold(similar_models, much_better_candidate):
    reference, candidate = much_better_candidate
    by_range = paired_bootstrap(reference, candidate, n_resamples=500, min_types=2).bar_by_range
    assert by_range["clears_low_end"] and by_range["clears_high_end"] and not by_range["worse_low_end"]

    ## Similar models: the observed difference is +2 points, but its range includes 0, so nothing counts
    reference, candidate = similar_models
    result = paired_bootstrap(reference, candidate, n_resamples=500, min_types=1)
    assert result.pan_cancer["ci_low"] < 0 < result.pan_cancer["ci_high"]
    by_range = result.bar_by_range
    assert not by_range["clears_low_end"] and not by_range["worse_low_end"]
    assert by_range["types_up_low"] == (result.per_type["ci_low"] > 5).sum()


def test_bar_by_range_ignores_a_big_jump_in_a_tiny_type():
    ## big: 200 samples, both models right on the same ones. tiny: 6 samples over 2 folds, candidate minus reference
    ## per sample +1, 0, -1 in fold 0 (no change) and +1, +1, -1 in fold 1 (+33 points): +17 points on 6 samples
    classes = ["big", "tiny"]
    big_correct = [i % 4 != 0 for i in range(200)]
    folds = [i % 2 for i in range(200)] + [0, 0, 0, 1, 1, 1]
    true = ["big"] * 200 + ["tiny"] * 6
    reference = predictions_from(folds, true, big_correct + [False, False, True, False, False, True], classes)
    candidate = predictions_from(folds, true, big_correct + [True, False, False, True, True, False], classes)

    no_pan = dict(min_types=1, pan_cancer_points=(100, 100))
    assert compare(reference, candidate, **no_pan)["clears_low_end"]  ## the point estimate fires

    result = paired_bootstrap(reference, candidate, n_resamples=500, **no_pan)
    tiny = result.per_type.loc["tiny"]
    assert tiny["points"] == pytest.approx(100 / 6) and tiny["ci_low"] < 0 < tiny["ci_high"]
    assert not result.bar_by_range["clears_low_end"]  ## the range doesn't
