"""
Metrics on a predictions table from `cross_val_predictions()` (columns "fold", "true", then one per class)

The deciding metric is Luan's (J, 2026-12-17): top-1 accuracy per fold, then the mean across folds, pan-cancer and per
cancer type. "More than marginal": more than 2-3 points pan-cancer, or more than 5-10 points for at least 5 cancer
types (`compare()`). Everything else here is a diagnostic. How much of a difference could be noise: `uncertainty.py`.
"""

from __future__ import annotations

from typing import Callable

import numpy as np
import pandas as pd

from cuppapy.evaluation.cross_validate import FOLD_COLUMN, META_COLUMNS, TRUE_COLUMN


## Basics ================================
def class_columns(predictions: pd.DataFrame) -> list[str]:
    return [c for c in predictions.columns if c not in META_COLUMNS]


def _ranked_true(predictions: pd.DataFrame) -> np.ndarray:
    """Rank (0 = top) of the true class in each sample's probabilities. Ties are broken by class order"""
    classes = class_columns(predictions)
    proba = predictions[classes].to_numpy()
    true_idx = pd.Index(classes).get_indexer(predictions[TRUE_COLUMN])
    if (true_idx < 0).any():
        raise ValueError("Some true classes have no probability column")
    order = np.argsort(-proba, axis=1, kind="stable")
    return np.argmax(order == true_idx[:, None], axis=1)



def correct_top_k(predictions: pd.DataFrame, k: int = 1) -> pd.Series:
    """Per sample: is the true class among the k most probable?"""
    return pd.Series(_ranked_true(predictions) < k, index=predictions.index)


def confidence(predictions: pd.DataFrame) -> pd.Series:
    """Per sample: the highest probability"""
    return predictions[class_columns(predictions)].max(axis=1)


## Luan's metric ================================
def top1_by_fold(predictions: pd.DataFrame) -> pd.Series:
    """Pan-cancer top-1 accuracy of each fold"""
    return correct_top_k(predictions, 1).groupby(predictions[FOLD_COLUMN]).mean().rename("top1")


def top1_pan_cancer(predictions: pd.DataFrame) -> pd.Series:
    """Mean and spread (standard deviation) of the per-fold top-1 accuracy"""
    by_fold = top1_by_fold(predictions)
    return pd.Series({"mean_top1": by_fold.mean(), "sd_across_folds": by_fold.std(), "n_folds": len(by_fold)})


def top1_per_class(predictions: pd.DataFrame) -> pd.DataFrame:
    """
    Per true class: top-1 accuracy (recall) in each fold, then the mean across the folds that have the class. Also
    the spread across folds, the number of samples and the number of folds with the class.
    """
    correct = correct_top_k(predictions, 1)
    per_fold = correct.groupby([predictions[TRUE_COLUMN], predictions[FOLD_COLUMN]]).mean()
    grouped = per_fold.groupby(level=0)
    return pd.DataFrame({
        "mean_top1": grouped.mean(),
        "sd_across_folds": grouped.std(),
        "n_samples": predictions[TRUE_COLUMN].value_counts(),
        "n_folds": grouped.size(),
    }).rename_axis("class")


## Luan's bar ================================
def check_paired(reference: pd.DataFrame, candidate: pd.DataFrame) -> None:
    """Raises unless both tables cover the same samples, in the same folds, with the same true classes"""
    if not reference.index.equals(candidate.index) or not reference[FOLD_COLUMN].equals(candidate[FOLD_COLUMN]):
        raise ValueError("Reference and candidate must cover the same samples, in the same folds")
    if not reference[TRUE_COLUMN].equals(candidate[TRUE_COLUMN]):
        raise ValueError("Reference and candidate have different true classes")


def bar_status(
    pan_cancer: np.ndarray,
    per_type: np.ndarray,
    pan_cancer_points: tuple[float, float] = (2.0, 3.0),
    per_type_points: tuple[float, float] = (5.0, 10.0),
    min_types: int = 5,
) -> dict[str, np.ndarray]:
    """
    Luan's bar on differences in points, for one comparison or many at once (e.g. bootstrap resamples)

    Parameters
    ----------
    pan_cancer: array of shape (n,)
        Pan-cancer difference (candidate - reference) of each comparison

    per_type: array of shape (n, n_types)
        Per-type differences. NaN (a type missing from a comparison) counts as neither up nor down

    Returns
    -------
    dict of arrays of shape (n,): types_up_low/high, types_down_low/high, clears_low/high_end, worse_low/high_end
    """
    pan_cancer = np.asarray(pan_cancer, dtype=float)
    per_type = np.asarray(per_type, dtype=float)
    result = {}
    for end, (pan_threshold, type_threshold) in {
        "low": (pan_cancer_points[0], per_type_points[0]),
        "high": (pan_cancer_points[1], per_type_points[1]),
    }.items():
        up = (per_type > type_threshold).sum(axis=1)  ## NaN compares False
        down = (per_type < -type_threshold).sum(axis=1)
        result[f"types_up_{end}"] = up
        result[f"types_down_{end}"] = down
        result[f"clears_{end}_end"] = (pan_cancer > pan_threshold) | (up >= min_types)
        result[f"worse_{end}_end"] = (pan_cancer < -pan_threshold) | (down >= min_types)
    return result


def compare(
    reference: pd.DataFrame,
    candidate: pd.DataFrame,
    pan_cancer_points: tuple[float, float] = (2.0, 3.0),
    per_type_points: tuple[float, float] = (5.0, 10.0),
    min_types: int = 5,
    min_type_samples: int = 0,
) -> pd.Series:
    """
    Candidate vs reference on the same samples and folds, against Luan's bar

    The bar has a low and a high end: more than `pan_cancer_points` pan-cancer, or more than `per_type_points` for at
    least `min_types` cancer types. Both ends are reported.

    Parameters
    ----------
    min_type_samples: int, default 0
        Only types with at least this many samples count towards the per-type rule. A small type moves by many points
        when one or two samples flip. 0 counts every type, as in Luan's bar

    Returns
    -------
    pandas Series
        pan_cancer_points: difference in mean top-1 across folds (candidate - reference), in points
        per_fold_diff_sd: spread of the per-fold differences, in points. A difference well inside it is noise
        types_counted: types that count towards the per-type rule
        types_up_low / types_up_high: types up by more than the low / high per-type threshold
        types_down_low / types_down_high: same, down
        clears_low_end / clears_high_end: whether the candidate is better by the bar
        worse_low_end / worse_high_end: whether the candidate is worse by the bar (same thresholds, other way)
    """
    check_paired(reference, candidate)

    per_fold_diff = 100 * (top1_by_fold(candidate) - top1_by_fold(reference))
    pan = 100 * (top1_pan_cancer(candidate)["mean_top1"] - top1_pan_cancer(reference)["mean_top1"])
    ref_per_type = top1_per_class(reference)
    per_type = 100 * (top1_per_class(candidate)["mean_top1"] - ref_per_type["mean_top1"])
    per_type = per_type[ref_per_type["n_samples"] >= min_type_samples]

    status = bar_status(
        np.array([pan]), per_type.to_numpy()[None, :],
        pan_cancer_points=pan_cancer_points, per_type_points=per_type_points, min_types=min_types,
    )
    result = {"pan_cancer_points": pan, "per_fold_diff_sd": per_fold_diff.std(), "types_counted": len(per_type)}
    for key, value in status.items():
        result[key] = value[0].item()
    return pd.Series(result)


def per_type_differences(reference: pd.DataFrame, candidate: pd.DataFrame) -> pd.DataFrame:
    """Per cancer type: mean top-1 of each, and the difference in points (candidate - reference)"""
    ref, cand = top1_per_class(reference), top1_per_class(candidate)
    return pd.DataFrame({
        "reference": ref["mean_top1"],
        "candidate": cand["mean_top1"],
        "points": 100 * (cand["mean_top1"] - ref["mean_top1"]),
        "n_samples": ref["n_samples"],
    }).sort_values("points")


## Diagnostics ================================
def expected_calibration_error(predictions: pd.DataFrame, n_bins: int = 15) -> float:
    """
    Average gap between confidence (highest probability) and accuracy, over equal-width confidence bins, weighted by
    the share of samples in each bin
    """
    table = reliability_table(predictions, n_bins=n_bins)
    return float((table["accuracy"] - table["confidence"]).abs().mul(table["n"]).sum() / table["n"].sum())


def reliability_table(predictions: pd.DataFrame, n_bins: int = 10) -> pd.DataFrame:
    """Per confidence bin: mean confidence, accuracy and number of samples (empty bins left out)"""
    conf = confidence(predictions)
    bins = np.minimum((conf * n_bins).astype(int), n_bins - 1)
    return (
        pd.DataFrame({"bin": bins, "confidence": conf, "correct": correct_top_k(predictions, 1)})
        .groupby("bin").agg(confidence=("confidence", "mean"), accuracy=("correct", "mean"), n=("correct", "size"))
        .reset_index()
    )


def diagnostics(predictions: pd.DataFrame, high_confidence: float = 0.8, n_bins: int = 15) -> pd.Series:
    """Pooled over all samples (not per fold): top-1, top-3, calibration error, and accuracy at high confidence"""
    conf = confidence(predictions)
    correct = correct_top_k(predictions, 1)
    confident = conf >= high_confidence
    return pd.Series({
        "top1": correct.mean(),
        "top3": correct_top_k(predictions, 3).mean(),
        "ece": expected_calibration_error(predictions, n_bins=n_bins),
        "mean_confidence": conf.mean(),
        "coverage_at_high_confidence": confident.mean(),
        "accuracy_at_high_confidence": correct[confident].mean() if confident.any() else np.nan,
        "n_samples": len(predictions),
    })


def summary(predictions: pd.DataFrame) -> pd.Series:
    """Luan's pan-cancer metric and the diagnostics in one row"""
    return pd.concat([top1_pan_cancer(predictions), diagnostics(predictions)])


## Strata ================================
def by_stratum(
    predictions: pd.DataFrame,
    strata: pd.Series,
    metric: Callable[[pd.DataFrame], pd.Series] = summary,
) -> pd.DataFrame:
    """
    `metric` on each stratum's samples, one row per stratum

    Parameters
    ----------
    strata: pandas Series
        Stratum label per sample (any index superset of the predictions'). Samples with a missing label are left out
    """
    labels = strata.reindex(predictions.index)
    rows = {stratum: metric(predictions[labels == stratum]) for stratum in labels.dropna().unique()}
    return pd.DataFrame(rows).T.rename_axis("stratum")


def rna_availability(X: pd.DataFrame, pattern: str = "^gene_exp") -> pd.Series:
    """'with RNA' / 'DNA only' per sample, from the first column matching `pattern`"""
    first = X.filter(regex=pattern).iloc[:, 0]
    return pd.Series(np.where(first.notna(), "with RNA", "DNA only"), index=X.index, name="rna")


def snv_count_bins(
    X: pd.DataFrame,
    edges: tuple[float, ...] = (0, 1_000, 5_000, 20_000, float("inf")),
    column: str = "event.tmb.snv_count",
) -> pd.Series:
    """SNV-count bin per sample, labelled like '1,000-5,000'"""
    labels = [f"{int(lo):,}-{int(hi):,}" if np.isfinite(hi) else f"{int(lo):,}+" for lo, hi in zip(edges[:-1], edges[1:])]
    return pd.cut(X[column], list(edges), labels=labels, right=False).astype(object).rename("snv_count")
