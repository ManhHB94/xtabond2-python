"""Checks on simulated data; no external files needed."""
import numpy as np
import pandas as pd
import pytest

from xtabond2 import citation, gmm, iv, xtabond2


@pytest.fixture(scope="module")
def panel():
    rng = np.random.default_rng(12345)
    rows = []
    for i in range(200):
        a = rng.normal()
        x, y = a, 2 * a
        for t in range(-30, 8):
            x = 0.6 * x + 0.3 * a + rng.normal()
            y = 0.5 * y + x + a + rng.normal()
            if t >= 0:
                rows.append((i, 2000 + t, y, x))
    return pd.DataFrame(rows, columns=["id", "year", "y", "x"])


def test_levels_iv_equals_ols(panel):
    res = xtabond2(panel, "y x", "id", "year", ivstyle=[iv("x", equation="level")],
                   small=True, h=1)
    design = np.column_stack([panel.x, np.ones(len(panel))])
    ols = np.linalg.lstsq(design, panel.y, rcond=None)[0]
    np.testing.assert_allclose(res.params.to_numpy(), ols, rtol=1e-8)


def test_orthogonal_equals_difference_when_balanced(panel):
    opts = dict(gmmstyle=[gmm("L.y x")], noleveleq=True, robust=True)
    fd = xtabond2(panel, "y L.y x", "id", "year", **opts)
    fod = xtabond2(panel, "y L.y x", "id", "year", orthogonal=True, **opts)
    np.testing.assert_allclose(fd.params, fod.params, rtol=1e-6)


def test_output_and_citation(panel):
    res = xtabond2(panel, "y L.y x", "id", "year", gmmstyle=[gmm("L.y x")],
                          twostep=True, robust=True)
    assert "Arellano-Bond test for AR(1)" in res.summary()
    assert res.predict().notna().sum() == res.N
    assert "Roodman" in citation() and "@article" in citation(bibtex=True)
