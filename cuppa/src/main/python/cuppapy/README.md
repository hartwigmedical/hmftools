# cuppapy

Work-in-progress rewrite of the Python component of CUPPA. It sits next to `pycuppa`, which is still the package
used in production: the CUPPA Docker image installs only `pycuppa`, and the Java code runs `python -m cuppa.predict`.

The import name is `cuppapy`, so it does not clash with `pycuppa`, whose import name is `cuppa`.

## Development

cuppapy needs Python 3.11 and, for now, the same numpy, pandas and scikit-learn versions as pycuppa (see
`pyproject.toml`). Installing pycuppa in the same environment enables the tests that compare cuppapy's output with
pycuppa's; without it, those tests are skipped.

```
uv venv --python 3.11 .venv  ## Or: python3.11 -m venv .venv
source .venv/bin/activate
uv pip install -e ".[dev]"
uv pip install -e ../pycuppa  ## Optional: for tests/test_pycuppa_equivalence.py
python -m pytest tests
```

`python -m pytest` runs the tests with the venv's Python even if another `pytest` comes first on the PATH.

## Layout

- `cuppapy/components/`: preprocessing, feature selection, profile similarity, logistic regression, calibration and
  probability override components (plus `cuppapy/misc/utils.py`),
  copied from pycuppa (`cuppa/components/`). Two changes: the imports, and `logistic_regression.py` no longer silences
  scikit-learn's `ConvergenceWarning` for the whole program, as pycuppa does
- `cuppapy/classifier/sub_classifiers.py`: the five sub-classifiers (`GenPosClassifier`, `Snv96Classifier`,
  `EventClassifier`, `GeneExpClassifier`, `AltSjClassifier`) as explicit classes instead of pycuppa Pipelines
