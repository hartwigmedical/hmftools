"""
Cross-validation folds, grouped by patient, deterministic, and saved to disk so that every model is evaluated on the
same split

Within each class, patients are sorted by a hash of their ID and dealt round-robin into the folds. This keeps the
samples of a patient together, balances every class across the folds, and gives the same folds on every machine
without a random seed. It doesn't use scikit-learn's grouped splitters: before scikit-learn 1.8,
StratifiedGroupKFold(shuffle=True) loses most of its stratification.

Adding patients changes the deal, so a split is frozen by saving it (`save_folds()`) and reloading it
(`load_folds()`), not by recomputing it.
"""

from __future__ import annotations

import hashlib
import os
from collections.abc import Mapping

import pandas as pd


def stable_hash(value: str, salt: str = "") -> int:
    """Hash that is the same on every machine and Python run (unlike `hash()`)"""
    return int(hashlib.sha256((salt + str(value)).encode()).hexdigest()[:16], 16)


def patient_majority_class(y: pd.Series, groups: pd.Series) -> pd.Series:
    """
    Class per patient (index = patient id as a string): the class most of the patient's samples have, ties broken by
    the first class in sorted order
    """
    if not y.index.equals(groups.index):
        raise ValueError("`y` and `groups` must have the same index")
    return (
        pd.DataFrame({"patient": groups.astype(str), "cls": y.astype(str)})
        .groupby(["patient", "cls"]).size().rename("n").reset_index()
        .sort_values(["patient", "n", "cls"], ascending=[True, False, True])
        .drop_duplicates("patient")
        .set_index("patient")["cls"]
    )


def assign_folds(y: pd.Series, groups: pd.Series, n_folds: int = 10, salt: str = "cuppa") -> pd.Series:
    """
    Fold per sample

    Parameters
    ----------
    y: pandas Series
        Class per sample (index = sample id)

    groups: pandas Series
        Patient per sample, same index as `y`. A patient's samples all go to the same fold

    n_folds: int

    salt: str
        Changes the hash, so a different salt gives a different split

    Returns
    -------
    pandas Series of int, same index as `y`, named "fold"
        Patients with samples of several classes are dealt with the class most of their samples have (ties: the first
        class in sorted order). The deal carries on from one class to the next, so the folds also differ in size by at
        most one patient overall.
    """
    if n_folds < 2:
        raise ValueError("n_folds must be at least 2")

    patient_class = patient_majority_class(y, groups)

    patient_fold = {}
    position = 0
    for cls in sorted(patient_class.unique()):
        patients = sorted(patient_class.index[patient_class == cls], key=lambda p: (stable_hash(p, salt), p))
        for patient in patients:
            patient_fold[patient] = position % n_folds
            position += 1

    return groups.astype(str).map(patient_fold).astype(int).rename("fold")


def save_folds(folds: pd.Series, path: str | os.PathLike) -> None:
    """Writes sample_id and fold as a tab-separated file"""
    folds.rename("fold").rename_axis("sample_id").to_csv(path, sep="\t")


def load_folds(path: str | os.PathLike, samples: pd.Index | None = None) -> pd.Series:
    """
    Reads a saved split. With `samples`, checks that the file covers exactly those samples and returns the folds in
    their order.
    """
    folds = pd.read_csv(path, sep="\t", index_col="sample_id")["fold"].astype(int)
    folds.index = folds.index.astype(str)

    if samples is not None:
        samples = pd.Index(samples)
        samples_str = samples.astype(str)
        missing, extra = samples_str.difference(folds.index), folds.index.difference(samples_str)
        if len(missing) or len(extra):
            raise ValueError(
                "Saved folds don't match the samples: %i samples have no fold, %i folds have no sample"
                % (len(missing), len(extra))
            )
        folds = folds.loc[samples_str]
        folds.index = samples  ## the caller's own ids, not their string form

    return folds


def select_classes(
    y: pd.Series,
    groups: pd.Series,
    class_mapping: Mapping[str, str] | None = None,
    min_patients_per_class: int | None = None,
) -> tuple[pd.Series, pd.DataFrame]:
    """
    Class settings applied before the folds are drawn

    Parameters
    ----------
    class_mapping: dict, default None
        Old class -> new class, e.g. to merge subtypes into a coarser class. Classes not in the mapping keep their name

    min_patients_per_class: int, default None
        Classes with fewer patients (after mapping) are dropped. Each fold needs patients of every class

    Returns
    -------
    (y, report)
        `y` relabelled, without the samples of dropped classes. `report`: per class (after mapping), the number of
        patients and samples, and whether it was kept
    """
    y = y.map(lambda c: class_mapping.get(c, c)) if class_mapping else y.copy()

    report = (
        pd.DataFrame({"cls": y, "patient": groups.loc[y.index]})
        .groupby("cls").agg(n_patients=("patient", "nunique"), n_samples=("patient", "size"))
    )
    report["kept"] = True if min_patients_per_class is None else report["n_patients"] >= min_patients_per_class

    kept_classes = report.index[report["kept"]]
    return y[y.isin(kept_classes)], report.rename_axis("class")
