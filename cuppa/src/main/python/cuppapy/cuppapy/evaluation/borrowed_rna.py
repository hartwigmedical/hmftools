"""
What happens to a sample of a cancer type with few or no RNA samples in training, if it comes with RNA

The cohort's DNA-only samples are the ones to ask: each fold's model predicts its held-out DNA-only samples as they
are, and again with RNA borrowed from the training samples (`cross_val_predictions_with_variants()`). A model that
keeps a sample's call when RNA appears is fine; one that loses it penalises the types RNA was rarely measured for.

Two ways to borrow RNA:
- "median": every RNA feature set to its median over the training samples with RNA. Close to "an RNA profile that
  says nothing in particular"
- "random": the RNA features of a random training sample with RNA from another cancer type. The harsh case: the
  borrowed RNA points to the wrong type

Neither is what a real sample's RNA looks like: real RNA of the right type would help. The check asks whether the
DNA-based call survives RNA the model can't place.
"""

from __future__ import annotations

from typing import Literal

import numpy as np
import pandas as pd

from cuppapy.classifier.random_forest import default_rna_builders
from cuppapy.evaluation.cross_validate import AS_IS, TestVariant
from cuppapy.evaluation.folds import stable_hash
from cuppapy.evaluation.metrics import class_columns, correct_top_k

VARIANT_NAMES = {"median": "borrowed RNA (median)", "random": "borrowed RNA (other type)"}


def rna_columns(X: pd.DataFrame) -> list[str]:
    """The RNA sub-classifiers' feature columns"""
    return [column for builder in default_rna_builders() for column in builder.select_features(X).columns]


def has_rna(X: pd.DataFrame) -> pd.Series:
    """Samples with data for every RNA sub-classifier (each one's first column), as the two-forest model routes them"""
    return pd.concat(
        [builder.select_features(X).iloc[:, 0].notna() for builder in default_rna_builders()], axis="columns"
    ).all(axis=1)


def borrowed_rna_variant(donor: Literal["median", "random"], seed: int = 0) -> TestVariant:
    """
    A test variant for `cross_val_predictions_with_variants()`: the fold's DNA-only test samples, with RNA borrowed
    from the fold's training samples with RNA
    """
    if donor not in ("median", "random"):
        raise ValueError("donor must be 'median' or 'random'")

    def variant(X_train: pd.DataFrame, y_train: pd.Series, X_test: pd.DataFrame, y_test: pd.Series) -> pd.DataFrame:
        columns = rna_columns(X_test)
        targets = X_test[~has_rna(X_test)].copy()
        donors = X_train[has_rna(X_train)]
        if targets.empty or donors.empty:
            return targets.iloc[0:0]

        if donor == "median":
            targets[columns] = np.broadcast_to(donors[columns].median().to_numpy(), (len(targets), len(columns)))
            return targets

        ## Seeded per fold by its first test sample, so a rerun borrows the same RNA
        rng = np.random.default_rng([seed, stable_hash(str(X_test.index[0])) % (2**32)])
        donor_types = y_train.loc[donors.index].to_numpy()
        test_types = y_test.loc[targets.index].to_numpy()
        picked = []
        for sample_type in test_types:
            candidates = np.flatnonzero(donor_types != sample_type)
            if not len(candidates):  ## every training sample with RNA is of this type
                candidates = np.arange(len(donors))
            picked.append(donors.index[rng.choice(candidates)])
        targets[columns] = donors.loc[picked, columns].to_numpy()
        return targets

    return variant


def borrowed_rna_summary(
    predictions: dict[str, pd.DataFrame],
    rna_samples_per_type: pd.Series | None = None,
) -> pd.DataFrame:
    """
    Per cancer type, on the DNA-only samples: top-1 and the mean probability of the true type, as they are and with
    each borrowed RNA, pooled over folds

    Parameters
    ----------
    predictions: output of `cross_val_predictions_with_variants()` with borrowed-RNA variants
    rna_samples_per_type: samples with RNA per type in the cohort, shown alongside
    """
    variants = [name for name in predictions if name != AS_IS]
    reference = predictions[variants[0]].index if variants else pd.Index([])
    rows = {}
    for name in [AS_IS, *variants]:
        table = predictions[name].loc[reference]
        true_proba = pd.Series(
            table[class_columns(table)].to_numpy()[np.arange(len(table)), pd.Index(class_columns(table)).get_indexer(table["true"])],
            index=table.index,
        )
        by_type = pd.DataFrame({"top1": correct_top_k(table, 1), "true_proba": true_proba}).groupby(table["true"]).mean()
        rows[(name, "top1")] = by_type["top1"]
        rows[(name, "true_class_probability")] = by_type["true_proba"]
    summary = pd.DataFrame(rows)
    summary.insert(0, ("", "n_dna_only_samples"), predictions[AS_IS].loc[reference, "true"].value_counts())
    if rna_samples_per_type is not None:
        summary.insert(1, ("", "n_rna_samples_in_cohort"), rna_samples_per_type.reindex(summary.index).fillna(0).astype(int))
    summary.columns = pd.MultiIndex.from_tuples(summary.columns)
    return summary.rename_axis("class")
