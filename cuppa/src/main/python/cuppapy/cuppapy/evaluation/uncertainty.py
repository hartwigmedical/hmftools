"""
How much of a difference between two models' cross-validated predictions could be noise

Luan's bar (`metrics.compare()`) is a point estimate. These checks put a range or a p-value on it. Both prediction
tables must cover the same samples in the same folds.

- `fold_paired_test()`: t-test on the per-fold differences, plain and with the Nadeau-Bengio correction. The
  correction widens the range because the folds' training sets overlap, so their scores aren't independent
- `mcnemar_test()`: exact test on the samples that one model gets right and the other wrong, pooled over folds
- `paired_bootstrap()`: resamples patients within each cancer type and recomputes Luan's metric, giving ranges
  pan-cancer and per type, and how often the bar is cleared across resamples
- `permutation_test()`: swaps the two models' predictions per patient at random, giving p-values pan-cancer and per
  type, and how often the bar is cleared when the two models are interchangeable

The bootstrap and the permutation test only see test-set noise, i.e. which patients happened to be in the cohort.
They don't refit the models, so they miss the noise from training. The corrected t-test is the one that tries to
cover both.

Patients: pass `groups` (patient per sample) so that resampling and swapping move a patient's samples together. If a
patient has only one sample, or `groups` is left out, every sample is its own patient.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats

from cuppapy.evaluation.cross_validate import FOLD_COLUMN, TRUE_COLUMN
from cuppapy.evaluation.folds import patient_majority_class
from cuppapy.evaluation.metrics import bar_status, check_paired, correct_top_k, top1_by_fold

_BATCH_SIZE = 250  ## resamples or permutations computed at once, to bound memory on large cohorts


## Fold-level t-test ================================
def fold_paired_test(reference: pd.DataFrame, candidate: pd.DataFrame, ci: float = 0.95) -> pd.Series:
    """
    Paired t-test on the per-fold top-1 differences (candidate - reference), in points

    The plain test treats the folds as independent. They aren't: any two folds share most of their training samples,
    which makes the per-fold differences agree more than they should and the plain range too narrow. The Nadeau-Bengio
    correction (Machine Learning 2003) inflates the variance from 1/k to 1/k + n_test/n_train.

    Returns
    -------
    pandas Series
        points, sd_across_folds, n_folds, then p_value / ci_low / ci_high, plain and corrected
    """
    check_paired(reference, candidate)
    diffs = 100 * (top1_by_fold(candidate) - top1_by_fold(reference))
    k = len(diffs)
    if k < 2:
        raise ValueError("Need at least 2 folds")

    fold_sizes = reference[FOLD_COLUMN].value_counts()
    n_test = fold_sizes.mean()
    n_train = len(reference) - n_test

    mean, sd = diffs.mean(), diffs.std()
    result = {"points": mean, "sd_across_folds": sd, "n_folds": k}
    for name, variance_factor in {"plain": 1 / k, "corrected": 1 / k + n_test / n_train}.items():
        se = sd * np.sqrt(variance_factor)
        if se > 0:
            p_value = 2 * stats.t.sf(abs(mean) / se, df=k - 1)
            half_width = stats.t.ppf(0.5 + ci / 2, df=k - 1) * se
        else:  ## every fold moved by the same amount
            p_value, half_width = (1.0 if mean == 0 else 0.0), 0.0
        result[f"p_value_{name}"] = p_value
        result[f"ci_low_{name}"] = mean - half_width
        result[f"ci_high_{name}"] = mean + half_width
    return pd.Series(result)


## McNemar ================================
def mcnemar_test(reference: pd.DataFrame, candidate: pd.DataFrame) -> pd.Series:
    """
    Exact McNemar test on top-1, pooled over folds

    Only the samples where the models disagree carry information: if the models are equally good, a disagreement is
    as likely to go either way, so the count in favour of the candidate is binomial(n_disagree, 1/2). Treats samples
    as independent, which they aren't if a patient has several.

    Returns
    -------
    pandas Series
        both_right, only_reference_right, only_candidate_right, both_wrong, p_value (two-sided)
    """
    check_paired(reference, candidate)
    ref, cand = correct_top_k(reference, 1), correct_top_k(candidate, 1)
    only_ref, only_cand = int((ref & ~cand).sum()), int((~ref & cand).sum())
    n_disagree = only_ref + only_cand
    p_value = stats.binomtest(only_cand, n_disagree, 0.5).pvalue if n_disagree else 1.0
    return pd.Series({
        "both_right": int((ref & cand).sum()),
        "only_reference_right": only_ref,
        "only_candidate_right": only_cand,
        "both_wrong": int((~ref & ~cand).sum()),
        "p_value": p_value,
    })


## Shared machinery for the bootstrap and the permutation test ================================
def _one_hot(codes: np.ndarray, n: int) -> np.ndarray:
    matrix = np.zeros((len(codes), n))
    matrix[np.arange(len(codes)), codes] = 1.0
    return matrix


@dataclass
class _Layout:
    """Per-sample differences and the fold / cancer type structure of Luan's metric, as matrices"""

    diff: np.ndarray            ## per sample: candidate correct - reference correct, in {-1, 0, 1}
    fold_matrix: np.ndarray     ## samples x folds
    cell_matrix: np.ndarray     ## samples x (type, fold) cells
    cell_type_matrix: np.ndarray  ## cells x types
    types: pd.Index
    n_samples_per_type: pd.Series
    n_patients_per_type: pd.Series
    patient_codes: np.ndarray   ## per sample: position of its patient in `patients`
    patients: pd.Index
    patient_class: pd.Series    ## per patient: majority class, for stratified resampling


def _layout(reference: pd.DataFrame, candidate: pd.DataFrame, groups: pd.Series | None) -> _Layout:
    check_paired(reference, candidate)
    true = reference[TRUE_COLUMN].astype(str)

    if groups is None:
        patient = pd.Series(reference.index.astype(str), index=reference.index)
    else:
        patient = groups.reindex(reference.index)
        if patient.isna().any():
            raise ValueError("%i samples have no patient in `groups`" % patient.isna().sum())
        patient = patient.astype(str)

    fold_codes, folds = pd.factorize(reference[FOLD_COLUMN])
    types = pd.Index(sorted(true.unique()))
    type_codes = types.get_indexer(true)
    cell_codes, cells = pd.factorize(pd.MultiIndex.from_arrays([type_codes, fold_codes]))
    cell_type_codes = np.asarray(cells.get_level_values(0))
    patient_codes, patients = pd.factorize(patient)

    return _Layout(
        diff=(correct_top_k(candidate, 1).to_numpy(float) - correct_top_k(reference, 1).to_numpy(float)),
        fold_matrix=_one_hot(fold_codes, len(folds)),
        cell_matrix=_one_hot(cell_codes, len(cells)),
        cell_type_matrix=_one_hot(cell_type_codes, len(types)),
        types=types,
        n_samples_per_type=true.value_counts().reindex(types),
        n_patients_per_type=patient.groupby(true).nunique().reindex(types),
        patient_codes=patient_codes,
        patients=pd.Index(patients),
        patient_class=patient_majority_class(true, patient).reindex(patients),
    )


def _ratio(numerator: np.ndarray, denominator: np.ndarray) -> np.ndarray:
    """numerator / denominator (broadcast to the numerator's shape), NaN where the denominator is 0"""
    denominator = np.broadcast_to(denominator, numerator.shape)
    return np.divide(numerator, denominator, out=np.full(numerator.shape, np.nan), where=denominator > 0)


def _nanmean_columns(values: np.ndarray, membership: np.ndarray) -> np.ndarray:
    """Mean of the non-NaN values in each group of columns (membership: columns x groups), NaN for empty groups"""
    present = ~np.isnan(values)
    return _ratio(np.where(present, values, 0.0) @ membership, present.astype(float) @ membership)


def _luans_differences(layout: _Layout, signed_weights: np.ndarray, weights: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Luan's metric, candidate - reference in points, for many reweightings of the samples at once

    Per fold (or per type and fold), the weighted mean of the per-sample differences, then the mean over folds. A fold
    or cell with no weight is left out, as `top1_per_class()` leaves out folds without the class.

    Parameters
    ----------
    signed_weights: (n_draws, n_samples), the weight multiplying each sample's difference
    weights: (n_draws, n_samples) or (1, n_samples), the weight counting each sample in the denominator

    Returns
    -------
    (pan_cancer of shape (n_draws,), per_type of shape (n_draws, n_types))
    """
    numerator = signed_weights * layout.diff
    per_fold = _ratio(numerator @ layout.fold_matrix, weights @ layout.fold_matrix)
    per_cell = _ratio(numerator @ layout.cell_matrix, weights @ layout.cell_matrix)
    pan = _nanmean_columns(per_fold, np.ones((per_fold.shape[1], 1)))[:, 0]
    return 100 * pan, 100 * _nanmean_columns(per_cell, layout.cell_type_matrix)


def _bootstrap_weights(layout: _Layout, rng: np.random.Generator, n_draws: int) -> np.ndarray:
    """
    (n_draws, n_samples): how many times each sample is drawn. Patients are drawn with replacement within their
    class, as many as the class has, and a patient's samples share its count
    """
    classes = layout.patient_class.to_numpy()
    patient_weights = np.zeros((n_draws, len(layout.patients)))
    for cls in pd.unique(classes):
        members = np.flatnonzero(classes == cls)
        patient_weights[:, members] = rng.multinomial(len(members), np.full(len(members), 1 / len(members)), size=n_draws)
    return patient_weights[:, layout.patient_codes]


def _permutation_signs(layout: _Layout, rng: np.random.Generator, n_draws: int) -> np.ndarray:
    """(n_draws, n_samples): -1 where the two models' predictions are swapped, the same for all of a patient's samples"""
    return rng.choice([-1.0, 1.0], size=(n_draws, len(layout.patients)))[:, layout.patient_codes]


def _observed(layout: _Layout) -> tuple[float, np.ndarray]:
    ones = np.ones((1, len(layout.diff)))
    pan, per_type = _luans_differences(layout, ones, ones)
    return float(pan[0]), per_type[0]


def _bar_shares(
    pan: np.ndarray, per_type: np.ndarray, counted: np.ndarray,
    pan_cancer_points: tuple[float, float], per_type_points: tuple[float, float], min_types: int,
) -> pd.Series:
    status = bar_status(
        pan, per_type[:, counted],
        pan_cancer_points=pan_cancer_points, per_type_points=per_type_points, min_types=min_types,
    )
    return pd.Series({
        f"share_{key}": float(status[key].mean())
        for key in ("clears_low_end", "clears_high_end", "worse_low_end", "worse_high_end")
    })


def _finite_quantiles(values: np.ndarray, quantiles: tuple[float, float]) -> tuple[float, float]:
    finite = values[np.isfinite(values)]
    if not len(finite):
        return np.nan, np.nan
    low, high = np.quantile(finite, quantiles)
    return float(low), float(high)


## Paired bootstrap ================================
@dataclass
class BootstrapResult:
    pan_cancer: pd.Series
    """points (observed), ci_low, ci_high, share_above_zero, n_resamples"""

    per_type: pd.DataFrame
    """Per type: points (observed), ci_low, ci_high, share_above_zero, n_samples, n_patients"""

    bar: pd.Series
    """Share of resamples in which the candidate clears / is worse by Luan's bar, at each end"""

    bar_by_range: pd.Series
    """
    Luan's bar read on the ranges instead of the observed differences: a type counts as up only if its whole range is
    past the threshold (low end of the range above +5 / +10), as down only if its whole range is below -5 / -10, and
    likewise pan-cancer. Same keys as `metrics.bar_status()`
    """

    pan_cancer_resamples: pd.Series
    """Pan-cancer difference in each resample, for plotting"""


def paired_bootstrap(
    reference: pd.DataFrame,
    candidate: pd.DataFrame,
    groups: pd.Series | None = None,
    n_resamples: int = 2000,
    ci: float = 0.95,
    seed: int = 0,
    pan_cancer_points: tuple[float, float] = (2.0, 3.0),
    per_type_points: tuple[float, float] = (5.0, 10.0),
    min_types: int = 5,
    min_type_samples: int = 0,
) -> BootstrapResult:
    """
    Range of Luan's metric difference from resampling patients

    Each resample draws, within each cancer type, as many patients as the type has, with replacement (a patient counts
    under the class most of its samples have). A drawn patient brings all its samples, in their own folds. Luan's
    metric is recomputed on each resample for both models, and the range is the central `ci` share of the differences
    (percentile interval).

    Parameters
    ----------
    groups: pandas Series, default None
        Patient per sample. Without it, every sample is its own patient

    min_type_samples: int, default 0
        As in `compare()`: only types with at least this many samples count towards the bar's per-type rule
    """
    layout = _layout(reference, candidate, groups)
    rng = np.random.default_rng(seed)

    pan_draws, per_type_draws = [], []
    for start in range(0, n_resamples, _BATCH_SIZE):
        sample_weights = _bootstrap_weights(layout, rng, min(_BATCH_SIZE, n_resamples - start))
        pan, per_type = _luans_differences(layout, sample_weights, sample_weights)
        pan_draws.append(pan)
        per_type_draws.append(per_type)
    pan_draws, per_type_draws = np.concatenate(pan_draws), np.concatenate(per_type_draws)

    observed_pan, observed_per_type = _observed(layout)
    quantiles = (0.5 - ci / 2, 0.5 + ci / 2)

    low, high = _finite_quantiles(pan_draws, quantiles)
    pan_cancer = pd.Series({
        "points": observed_pan, "ci_low": low, "ci_high": high,
        "share_above_zero": float((pan_draws > 0).mean()), "n_resamples": n_resamples,
    })

    rows = []
    for i, cls in enumerate(layout.types):
        draws = per_type_draws[:, i]
        draws = draws[np.isfinite(draws)]  ## a resample can miss a type whose patients count under another class
        low, high = _finite_quantiles(draws, quantiles)
        rows.append({
            "points": observed_per_type[i], "ci_low": low, "ci_high": high,
            "share_above_zero": float((draws > 0).mean()) if len(draws) else np.nan,
        })
    per_type = pd.DataFrame(rows, index=pd.Index(layout.types, name="class"))
    per_type["n_samples"] = layout.n_samples_per_type.to_numpy()
    per_type["n_patients"] = layout.n_patients_per_type.to_numpy()

    counted = (per_type["n_samples"] >= min_type_samples).to_numpy()
    bar = _bar_shares(pan_draws, per_type_draws, counted, pan_cancer_points, per_type_points, min_types)

    thresholds = dict(pan_cancer_points=pan_cancer_points, per_type_points=per_type_points, min_types=min_types)
    ## "up" and "clears" from the low ends of the ranges, "down" and "worse" from the high ends
    from_low = bar_status([pan_cancer["ci_low"]], per_type["ci_low"].to_numpy()[None, counted], **thresholds)
    from_high = bar_status([pan_cancer["ci_high"]], per_type["ci_high"].to_numpy()[None, counted], **thresholds)
    bar_by_range = pd.Series({
        key: (from_low if key.startswith(("types_up", "clears")) else from_high)[key][0].item() for key in from_low
    })

    return BootstrapResult(
        pan_cancer=pan_cancer,
        per_type=per_type,
        bar=bar,
        bar_by_range=bar_by_range,
        pan_cancer_resamples=pd.Series(pan_draws, name="points").rename_axis("resample"),
    )


## Permutation test ================================
@dataclass
class PermutationResult:
    pan_cancer: pd.Series
    """points (observed), p_value (two-sided), n_permutations"""

    per_type: pd.DataFrame
    """Per type: points (observed), p_value (two-sided), q_value (Benjamini-Hochberg over the types), n_samples, n_patients"""

    bar_by_chance: pd.Series
    """Share of permutations in which Luan's bar is cleared / failed although the models are interchangeable"""


def permutation_test(
    reference: pd.DataFrame,
    candidate: pd.DataFrame,
    groups: pd.Series | None = None,
    n_permutations: int = 2000,
    seed: int = 0,
    pan_cancer_points: tuple[float, float] = (2.0, 3.0),
    per_type_points: tuple[float, float] = (5.0, 10.0),
    min_types: int = 5,
    min_type_samples: int = 0,
) -> PermutationResult:
    """
    Paired permutation test: if the two models were interchangeable, swapping their predictions for a patient wouldn't
    change anything

    Each permutation swaps the two models' predictions for each patient with probability 1/2 (all of a patient's
    samples together) and recomputes Luan's metric difference. The p-value is the share of permutations at least as
    far from zero as the observed difference (with the observed one counted in, so it is never 0).

    `bar_by_chance` answers: with no real difference, how often would the bar say there is one? A high share means the
    per-type rule fires on noise for this cohort, e.g. because many types are small.
    """
    layout = _layout(reference, candidate, groups)
    rng = np.random.default_rng(seed)
    ones = np.ones((1, len(layout.diff)))

    pan_draws, per_type_draws = [], []
    for start in range(0, n_permutations, _BATCH_SIZE):
        signs = _permutation_signs(layout, rng, min(_BATCH_SIZE, n_permutations - start))
        pan, per_type = _luans_differences(layout, signs, ones)
        pan_draws.append(pan)
        per_type_draws.append(per_type)
    pan_draws, per_type_draws = np.concatenate(pan_draws), np.concatenate(per_type_draws)

    observed_pan, observed_per_type = _observed(layout)
    tolerance = 1e-9  ## the same difference reached by another route can differ in the last bits

    def p_value(draws: np.ndarray, observed: float) -> float:
        return float((1 + (np.abs(draws) >= abs(observed) - tolerance).sum()) / (1 + len(draws)))

    pan_cancer = pd.Series({
        "points": observed_pan, "p_value": p_value(pan_draws, observed_pan), "n_permutations": n_permutations,
    })

    per_type = pd.DataFrame(
        {
            "points": observed_per_type,
            "p_value": [p_value(per_type_draws[:, i], observed_per_type[i]) for i in range(len(layout.types))],
        },
        index=pd.Index(layout.types, name="class"),
    )
    per_type["q_value"] = stats.false_discovery_control(per_type["p_value"].to_numpy(), method="bh")
    per_type["n_samples"] = layout.n_samples_per_type.to_numpy()
    per_type["n_patients"] = layout.n_patients_per_type.to_numpy()

    counted = (per_type["n_samples"] >= min_type_samples).to_numpy()
    bar_by_chance = _bar_shares(pan_draws, per_type_draws, counted, pan_cancer_points, per_type_points, min_types)

    return PermutationResult(pan_cancer=pan_cancer, per_type=per_type, bar_by_chance=bar_by_chance)
