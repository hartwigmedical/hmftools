"""
Checks that each cuppapy sub-classifier gives the same probabilities as the pycuppa Pipeline it replaces

Uses pycuppa's mock training data. Needs pycuppa installed in the same environment (`pip install -e ../pycuppa`),
with the same scikit-learn, pandas and numpy versions. The tests are skipped when pycuppa is not installed.
"""

from __future__ import annotations

import os

import pandas as pd
import pytest
from sklearn.compose import make_column_selector
from sklearn.model_selection import train_test_split

from cuppapy.classifier.sub_classifiers import (
    AltSjClassifier,
    EventClassifier,
    GeneExpClassifier,
    GenPosClassifier,
    Snv96Classifier,
)

pycuppa_classifiers = pytest.importorskip("cuppa.classifier.classifiers")
pycuppa_constants = pytest.importorskip("cuppa.constants")

PycuppaSubClassifiers = pycuppa_classifiers.SubClassifiers

CLASSIFIER_PAIRS = [
    pytest.param(GenPosClassifier, PycuppaSubClassifiers.GenPosClassifier, id="gen_pos"),
    pytest.param(Snv96Classifier, PycuppaSubClassifiers.Snv96Classifier, id="snv96"),
    pytest.param(EventClassifier, PycuppaSubClassifiers.EventClassifier, id="event"),
    pytest.param(GeneExpClassifier, PycuppaSubClassifiers.GeneExpClassifier, id="gene_exp"),
    pytest.param(AltSjClassifier, PycuppaSubClassifiers.AltSjClassifier, id="alt_sj"),
]

## Same operations on the same data, so differences should only come from floating point noise, if at all
RTOL = 1e-10


@pytest.fixture(scope="module")
def mock_training_data() -> tuple[pd.DataFrame, pd.Series]:
    training_dir = os.path.join(pycuppa_constants.MOCK_DATA_DIR, "training_data")
    X = pd.read_table(os.path.join(training_dir, "features.tsv.gz"), index_col=0)
    metadata = pd.read_table(os.path.join(training_dir, "metadata.tsv"), index_col=0)
    y = metadata["CancerSubtype"]
    return X, y


def pycuppa_input(X: pd.DataFrame, cls) -> pd.DataFrame:
    ## pycuppa's sub-classifier layer selects the columns before passing them to the Pipeline
    return X[make_column_selector(pattern=cls.feature_pattern())]


@pytest.mark.parametrize("cls, pycuppa_factory", CLASSIFIER_PAIRS)
def test_in_sample_probabilities_match(cls, pycuppa_factory, mock_training_data):
    X, y = mock_training_data

    expected = pycuppa_factory().fit_transform(pycuppa_input(X, cls), y)
    actual = cls().fit_transform(X, y)

    pd.testing.assert_frame_equal(actual, expected, check_exact=False, rtol=RTOL)


@pytest.mark.parametrize("cls, pycuppa_factory", CLASSIFIER_PAIRS)
def test_held_out_probabilities_match(cls, pycuppa_factory, mock_training_data):
    X, y = mock_training_data
    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.3, stratify=y, random_state=0)

    expected = pycuppa_factory().fit(pycuppa_input(X_train, cls), y_train).transform(pycuppa_input(X_test, cls))
    actual = cls().fit(X_train, y_train).predict_proba(X_test)

    pd.testing.assert_frame_equal(actual, expected, check_exact=False, rtol=RTOL)
