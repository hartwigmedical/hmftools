from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from sklearn.ensemble import RandomForestClassifier

from cuppapy.classifier.random_forest import CuppaRandomForest, TwoModelRandomForest
from cuppapy.evaluation.borrowed_rna import (
    VARIANT_NAMES,
    borrowed_rna_summary,
    borrowed_rna_variant,
    has_rna,
    rna_columns,
)
from cuppapy.evaluation.cross_validate import AS_IS, cross_val_predictions, cross_val_predictions_with_variants
from cuppapy.evaluation.folds import assign_folds


def small_forest(n_estimators: int = 30) -> RandomForestClassifier:
    return RandomForestClassifier(n_estimators=n_estimators, random_state=0, n_jobs=1)


@pytest.fixture(scope="module")
def no_rna_for_a(synthetic_data) -> tuple[pd.DataFrame, pd.Series, pd.Series]:
    """Synthetic data where every class-A sample is DNA-only; 5-fold split"""
    X, y = synthetic_data
    X = X.copy()
    X.loc[y == "A", rna_columns(X)] = np.nan
    folds = assign_folds(y, pd.Series(y.index, index=y.index), n_folds=5)
    return X, y, folds


## Predictions with test variants ================================
def test_variants_predict_changed_copies_without_refitting(synthetic_data):
    X, y = synthetic_data
    folds = assign_folds(y, pd.Series(y.index, index=y.index), n_folds=3)
    model = TwoModelRandomForest(model=small_forest(10), sex_filter=False, fusion_overrides_path=None)
    calls = []

    def first_two(X_train, y_train, X_test, y_test):
        calls.append(len(X_train))
        return X_test.iloc[:2]

    result = cross_val_predictions_with_variants(model, X, y, folds, variants={"first two": first_two})
    pd.testing.assert_frame_equal(result[AS_IS], cross_val_predictions(model, X, y, folds))
    assert len(result["first two"]) == 6 and len(calls) == 3
    ## Same model, same rows, nothing changed: the same probabilities
    pd.testing.assert_frame_equal(result["first two"], result[AS_IS].loc[result["first two"].index])


def test_variants_are_checked(synthetic_data):
    X, y = synthetic_data
    folds = assign_folds(y, pd.Series(y.index, index=y.index), n_folds=3)
    model = TwoModelRandomForest(model=small_forest(5), sex_filter=False, fusion_overrides_path=None)
    with pytest.raises(ValueError, match="reserved"):
        cross_val_predictions_with_variants(model, X, y, folds, variants={AS_IS: lambda *a: a[2]})
    with pytest.raises(ValueError, match="aren't in the test fold"):
        cross_val_predictions_with_variants(model, X, y, folds, variants={"train": lambda Xtr, ytr, Xte, yte: Xtr})


## Borrowing RNA ================================
def test_median_borrowing_fills_only_the_rna_of_dna_only_samples(no_rna_for_a):
    X, y, folds = no_rna_for_a
    test = folds == 0
    X_train, y_train, X_test, y_test = X[~test], y[~test], X[test], y[test]
    borrowed = borrowed_rna_variant("median")(X_train, y_train, X_test, y_test)

    assert set(borrowed.index) == set(X_test.index[~has_rna(X_test)])
    assert has_rna(borrowed).all()
    columns = rna_columns(X)
    expected = X_train.loc[has_rna(X_train), columns].median()
    pd.testing.assert_series_equal(borrowed[columns].iloc[0], expected, check_names=False)
    dna = [c for c in X.columns if c not in columns]
    pd.testing.assert_frame_equal(borrowed[dna], X_test.loc[borrowed.index, dna])


def test_random_borrowing_takes_another_types_rna_and_repeats(no_rna_for_a):
    X, y, folds = no_rna_for_a
    test = folds == 0
    args = (X[~test], y[~test], X[test], y[test])
    first = borrowed_rna_variant("random", seed=1)(*args)
    pd.testing.assert_frame_equal(first, borrowed_rna_variant("random", seed=1)(*args))

    columns = rna_columns(X)
    donors = X[~test][has_rna(X[~test])]
    for sample, row in first[columns].iterrows():
        match = donors.index[(donors[columns] == row.to_numpy()).all(axis=1)]
        assert len(match) and (y.loc[match] != y.loc[sample]).all()


def test_invalid_donor_raises():
    with pytest.raises(ValueError, match="donor must be"):
        borrowed_rna_variant("mean")


## The check, end to end ================================
@pytest.fixture(scope="module")
def borrowed_predictions(no_rna_for_a):
    X, y, folds = no_rna_for_a
    variants = {VARIANT_NAMES[d]: borrowed_rna_variant(d) for d in ("median", "random")}
    models = {
        "two RFs": TwoModelRandomForest(model=small_forest(), sex_filter=False, fusion_overrides_path=None),
        "two RFs, smooth mix": TwoModelRandomForest(model=small_forest(), sex_filter=False, fusion_overrides_path=None,
                                                     rna_mix="smooth"),
        "single RF": CuppaRandomForest(model=small_forest(), sex_filter=False, fusion_overrides_path=None),
    }
    return {name: cross_val_predictions_with_variants(m, X, y, folds, variants=variants) for name, m in models.items()}


def test_borrowed_rna_breaks_the_two_forests_without_a_mix_and_not_with_one(borrowed_predictions, no_rna_for_a):
    X, y, _ = no_rna_for_a
    summaries = {name: borrowed_rna_summary(p, has_rna(X).groupby(y).sum()) for name, p in borrowed_predictions.items()}
    harsh = VARIANT_NAMES["random"]

    ## Every class-A sample is DNA-only, and right as it is
    assert summaries["two RFs"].loc["A", ("", "n_dna_only_samples")] == 40
    assert summaries["two RFs"].loc["A", ("", "n_rna_samples_in_cohort")] == 0
    for summary in summaries.values():
        assert summary.loc["A", (AS_IS, "top1")] == 1.0

    ## With RNA, the plain two-forest model can't call A at all; the mix keeps the DNA call
    assert summaries["two RFs"].loc["A", (harsh, "top1")] == 0.0
    assert summaries["two RFs"].loc["A", (harsh, "true_class_probability")] == 0.0
    assert summaries["two RFs, smooth mix"].loc["A", (harsh, "top1")] > 0.9


def test_borrowed_rna_summary_layout(borrowed_predictions):
    summary = borrowed_rna_summary(borrowed_predictions["single RF"])
    assert summary.index.name == "class"
    assert list(summary.columns.get_level_values(0).unique()) == ["", AS_IS, *VARIANT_NAMES.values()]
    ## Only the DNA-only samples: 40 of A, 5 each of B and C
    assert summary[("", "n_dna_only_samples")].to_dict() == {"A": 40, "B": 5, "C": 5}
