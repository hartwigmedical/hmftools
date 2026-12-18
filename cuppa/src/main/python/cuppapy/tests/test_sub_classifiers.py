from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from sklearn.base import clone
from sklearn.ensemble import RandomForestClassifier
from sklearn.exceptions import NotFittedError
from sklearn.model_selection import StratifiedKFold

from cuppapy.classifier.sub_classifiers import (
    SUB_CLASSIFIERS,
    AltSjClassifier,
    EventClassifier,
    GeneExpClassifier,
    GenPosClassifier,
    Snv96Classifier,
)
from cuppapy.components.logistic_regression import LogisticRegression
from tests.synthetic_data import CLASSES

DNA_CLASSIFIERS = [GenPosClassifier, Snv96Classifier, EventClassifier]
RNA_CLASSIFIERS = [GeneExpClassifier, AltSjClassifier]


def has_rna(X: pd.DataFrame) -> pd.Series:
    return X.filter(regex="^gene_exp").notna().all(axis=1)


@pytest.fixture(scope="module")
def fitted(synthetic_data) -> dict[type, object]:
    X, y = synthetic_data
    return {cls: cls().fit(X, y) for cls in SUB_CLASSIFIERS}


@pytest.mark.parametrize("cls", SUB_CLASSIFIERS)
def test_select_features_keeps_own_columns_in_order(cls, synthetic_data):
    X, _ = synthetic_data
    selected = cls().select_features(X)

    expected_columns = [c for c in X.columns if c.startswith(cls.name)]
    assert list(selected.columns) == expected_columns
    assert selected.index.equals(X.index)


@pytest.mark.parametrize("cls", SUB_CLASSIFIERS)
def test_predict_proba_is_a_probability_table(cls, synthetic_data, fitted):
    X, _ = synthetic_data
    probs = fitted[cls].predict_proba(X)

    assert isinstance(probs, pd.DataFrame)
    assert list(probs.columns) == CLASSES
    assert list(fitted[cls].classes_) == CLASSES
    assert np.allclose(probs.sum(axis=1), 1)


@pytest.mark.parametrize("cls", DNA_CLASSIFIERS)
def test_dna_classifiers_return_every_sample(cls, synthetic_data, fitted):
    X, _ = synthetic_data
    assert fitted[cls].predict_proba(X).index.equals(X.index)


@pytest.mark.parametrize("cls", RNA_CLASSIFIERS)
def test_rna_classifiers_drop_samples_without_rna(cls, synthetic_data, fitted):
    X, _ = synthetic_data
    probs = fitted[cls].predict_proba(X)

    assert probs.index.equals(X.index[has_rna(X)])


@pytest.mark.parametrize("cls", SUB_CLASSIFIERS)
def test_learns_the_synthetic_signal(cls, synthetic_data, fitted):
    ## The synthetic data has a strong signal per class, so in-sample predictions should be almost all correct
    X, y = synthetic_data
    predicted = fitted[cls].predict(X)

    accuracy = (predicted == y.loc[predicted.index]).mean()
    assert accuracy > 0.9


@pytest.mark.parametrize("cls", SUB_CLASSIFIERS)
def test_transform_and_fit_transform_equal_predict_proba(cls, synthetic_data, fitted):
    X, y = synthetic_data
    probs = fitted[cls].predict_proba(X)

    pd.testing.assert_frame_equal(fitted[cls].transform(X), probs)
    pd.testing.assert_frame_equal(cls().fit_transform(X, y), probs)


@pytest.mark.parametrize("cls", SUB_CLASSIFIERS)
def test_fit_features_and_transform_features_agree(cls, synthetic_data):
    ## fit_features() returns the training data as the model sees it in fit(); transform_features() must give the same
    ## for the same samples, since CuppaRandomForest trains on the first and predicts on the second
    X, y = synthetic_data
    clf = cls()
    X_fit, y_fit = clf.fit_features(X, y)
    X_transform = clf.transform_features(X)

    pd.testing.assert_frame_equal(X_transform, X_fit)
    expected_samples = X.index[has_rna(X)] if cls in RNA_CLASSIFIERS else X.index
    assert list(X_fit.index) == list(expected_samples)
    assert list(y_fit.index) == list(expected_samples)


@pytest.mark.parametrize("cls", SUB_CLASSIFIERS)
def test_transform_features_before_fit_raises(cls, synthetic_data):
    X, _ = synthetic_data
    with pytest.raises(NotFittedError):
        cls().transform_features(X)


def test_event_classifier_uses_only_its_two_column_groups(synthetic_data, fitted):
    X, _ = synthetic_data
    features = fitted[EventClassifier]._transform_features(EventClassifier().select_features(X))

    assert features.columns.str.match(f"{EventClassifier.SELECTED_PATTERN}|{EventClassifier.SCALED_PATTERN}").all()
    assert features.filter(regex=EventClassifier.SCALED_PATTERN).shape[1] == 6 ## All SV and TMB columns are kept
    assert features.filter(regex="^event[.]driver").shape[1] > 0 ## chi2 keeps the class-specific drivers


@pytest.mark.parametrize("cls", SUB_CLASSIFIERS)
def test_default_model_is_pycuppa_logistic_regression(cls, fitted):
    model = fitted[cls].model_
    assert isinstance(model, LogisticRegression)
    assert model.penalty == "l1"
    assert model.C == (4 if cls in RNA_CLASSIFIERS else 1)


@pytest.mark.parametrize("cls", SUB_CLASSIFIERS)
def test_model_parameter_is_cloned_not_fitted(cls, synthetic_data):
    X, y = synthetic_data
    model = RandomForestClassifier(n_estimators=10, random_state=0)
    clf = cls(model=model).fit(X, y)

    assert clf.model_ is not model
    assert not hasattr(model, "classes_") ## The model passed in stays unfitted

    probs = clf.predict_proba(X)
    assert isinstance(probs, pd.DataFrame)
    assert list(probs.columns) == CLASSES


@pytest.mark.parametrize("cls", SUB_CLASSIFIERS)
def test_clone_keeps_parameters_and_drops_fitted_state(cls, fitted):
    clf = fitted[cls]
    cloned = clone(clf)

    assert cloned.get_params() == clf.get_params()
    assert not hasattr(cloned, "model_")


@pytest.mark.parametrize("cls", SUB_CLASSIFIERS)
def test_set_params(cls):
    clf = cls().set_params(model=RandomForestClassifier())
    assert isinstance(clf.model, RandomForestClassifier)


@pytest.mark.parametrize("cls", SUB_CLASSIFIERS)
def test_predict_before_fit_raises(cls, synthetic_data):
    X, _ = synthetic_data
    with pytest.raises(NotFittedError):
        cls().predict_proba(X)


@pytest.mark.parametrize("cls", SUB_CLASSIFIERS)
def test_out_of_fold_probabilities_with_clone(cls, synthetic_data):
    ## Out-of-fold probabilities, as needed for stacking (ticket A). This uses a clone-and-fit loop, not
    ## sklearn's cross_val_predict(), which does not fit these classes:
    ## - it label-encodes y to integers, and ProfileSimilarityTransformer prefixes class names with a string
    ## - the RNA sub-classifiers return fewer rows than they are given
    X, y = synthetic_data
    clf = cls()
    cv = StratifiedKFold(n_splits=3, shuffle=True, random_state=0)

    probs = pd.concat([
        clone(clf).fit(X.iloc[train], y.iloc[train]).predict_proba(X.iloc[test])
        for train, test in cv.split(X, y)
    ])

    expected_samples = X.index[has_rna(X)] if cls in RNA_CLASSIFIERS else X.index
    assert sorted(probs.index) == sorted(expected_samples)
    assert list(probs.columns) == CLASSES
    assert np.allclose(probs.sum(axis=1), 1)
