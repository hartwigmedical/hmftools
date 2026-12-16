from __future__ import annotations

import numpy as np
import pandas as pd

CLASSES = ["A", "B", "C"]
N_PER_CLASS = 40
N_NO_RNA_PER_CLASS = 5


def make_synthetic_data(seed: int = 0) -> tuple[pd.DataFrame, pd.Series]:
    """
    Small feature matrix with columns for all 5 sub-classifiers and a strong class signal in each, so that every
    component (including chi2 feature selection at FDR 0.001) has something to select

    The last `N_NO_RNA_PER_CLASS` samples of each class have no RNA data (NaN in all gene_exp and alt_sj columns)
    """
    rng = np.random.default_rng(seed)

    y = pd.Series(np.repeat(CLASSES, N_PER_CLASS), name="class")
    y.index = [f"sample_{i}" for i in range(len(y))]
    class_index = y.map({c: i for i, c in enumerate(CLASSES)}).to_numpy()
    n_samples = len(y)
    n_classes = len(CLASSES)

    def counts_with_class_blocks(n_cols: int, high: float, low: float) -> np.ndarray:
        ## Each class has elevated counts in its own block of columns
        block = np.arange(n_cols) * n_classes // n_cols
        rates = np.where(block[None, :] == class_index[:, None], high, low)
        return rng.poisson(rates).astype(float)

    def binary_with_class_blocks(n_cols: int, p_in: float, p_out: float) -> np.ndarray:
        block = np.arange(n_cols) * n_classes // n_cols
        p = np.where(block[None, :] == class_index[:, None], p_in, p_out)
        return (rng.random(p.shape) < p).astype(float)

    def expression_with_class_blocks(n_cols: int) -> np.ndarray:
        block = np.arange(n_cols) * n_classes // n_cols
        in_block = block[None, :] == class_index[:, None]
        return np.where(in_block, rng.uniform(50, 100, in_block.shape), rng.uniform(0, 2, in_block.shape))

    blocks = {
        "gen_pos": counts_with_class_blocks(30, high=20, low=2),
        "snv96": counts_with_class_blocks(96, high=15, low=3),
        "event.driver": binary_with_class_blocks(6, p_in=0.9, p_out=0.05),
        "event.fusion": binary_with_class_blocks(3, p_in=0.8, p_out=0.02),
        "event.virus": (rng.random((n_samples, 1)) < 0.1).astype(float),
        "event.trait": (rng.random((n_samples, 2)) < 0.5).astype(float),
        "event.sv": counts_with_class_blocks(3, high=80, low=20),
        "event.tmb": counts_with_class_blocks(3, high=5000, low=1000),
        "event.unused": rng.random((n_samples, 2)), ## Matches neither EventClassifier column group: must be ignored
        "gene_exp": expression_with_class_blocks(30),
        "alt_sj": np.log1p(expression_with_class_blocks(30)),
    }

    frames = []
    for prefix, values in blocks.items():
        columns = [f"{prefix}.f{i}" for i in range(values.shape[1])]
        frames.append(pd.DataFrame(values, index=y.index, columns=columns))
    X = pd.concat(frames, axis="columns")

    no_rna = y.groupby(y).tail(N_NO_RNA_PER_CLASS).index
    rna_columns = X.columns[X.columns.str.match("^(?:gene_exp|alt_sj)")]
    X.loc[no_rna, rna_columns] = np.nan

    return X, y

