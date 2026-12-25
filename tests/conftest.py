"""Data fixture. abdata is not redistributed with this repository."""
import os

import numpy as np
import pandas as pd
import pytest

URL = "https://www.stata-press.com/data/r19/abdata.dta"


@pytest.fixture(scope="session")
def abdata():
    """Load abdata from XTABOND2_ABDATA (.dta or .csv) or from Stata Press."""
    path = os.environ.get("XTABOND2_ABDATA", URL)
    try:
        data = pd.read_csv(path) if path.lower().endswith(".csv") else pd.read_stata(path)
    except OSError as err:
        pytest.skip(f"abdata unavailable: {err}")
    for name in ["n", "w", "k", "ys"]:                  # Stata float storage
        data[name] = data[name].astype("float32").astype(float)
    data["obsno"] = np.arange(1, len(data) + 1)
    data["one"] = 1
    return data
