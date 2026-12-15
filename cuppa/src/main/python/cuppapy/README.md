# cuppapy

Work-in-progress rewrite of the Python component of CUPPA. It sits next to `pycuppa`, which is still the package
used in production: the CUPPA Docker image installs only `pycuppa`, and the Java code runs `python -m cuppa.predict`.

The import name is `cuppapy`, so it does not clash with `pycuppa`, whose import name is `cuppa`.

## Development

```
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
pytest
```
