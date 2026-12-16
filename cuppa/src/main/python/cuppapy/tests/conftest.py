from __future__ import annotations

import pandas as pd
import pytest

from tests.synthetic_data import make_synthetic_data


@pytest.fixture(scope="session")
def synthetic_data() -> tuple[pd.DataFrame, pd.Series]:
    return make_synthetic_data()
