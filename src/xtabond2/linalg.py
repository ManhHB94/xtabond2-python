# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2003-2025 David Roodman (original Stata/Mata xtabond2)
# Copyright (C) 2026 Manh Hoang-Ba (Python port)
"""Generalized inverse, collinearity removal, grouped sums."""
import numpy as np


def mhb_syminv(_a, _tol=1e-11):
    """Generalized inverse like invsym(): largest raw pivot first, positive pivots only."""
    _a = (_a + _a.T) / 2
    _n = _a.shape[0]
    _w = np.array(_a, dtype=float)
    _d0 = np.abs(np.diag(_w)).copy()
    _free = _d0 > 0
    _keep = []
    while _free.any():
        _j = int(np.argmax(np.where(_free, np.diag(_w), -np.inf)))
        _free[_j] = False
        if not _w[_j, _j] > _tol * _d0[_j]:        # indefinite multiway meat
            continue
        _col = _w[:, _j].copy()
        _w -= np.outer(_col, _col / _col[_j])
        _keep.append(_j)
    _out = np.zeros((_n, _n))
    _ix = np.ix_(_keep, _keep)
    _sc = 1 / np.sqrt(_d0[_keep])                       # rescale for accuracy
    _out[_ix] = np.linalg.inv(_a[_ix] * np.outer(_sc, _sc)) * np.outer(_sc, _sc)
    _drop = np.ones(_n, bool)
    _drop[_keep] = False
    return _out, _drop


def mhb_rmcoll(_x, _hascons):
    """Port of _rmcoll(): kept column indices; constant (last column) always stays."""
    if _x.shape[1] <= 1:
        return np.arange(_x.shape[1])
    _p = _x.astype(np.longdouble)                        # quadcross() precision
    if _hascons:
        _c = _p[:, -1]
        _p = (_x - np.outer(_x[:, -1], np.asarray(_p.T @ _c / _c.sum(), float))).astype(
            np.longdouble)[:, :-1]
    _u = np.asarray(_p.T @ _p, float)
    with np.errstate(divide="ignore"):
        _d = np.where(np.diag(_u) > 0, 1 / np.sqrt(np.diag(_u)), 0.0)
    _u = (_u * _d[:, None]) * _d[None, :]
    _keep = np.flatnonzero(~mhb_syminv(_u)[1])
    return np.append(_keep, _x.shape[1] - 1) if _hascons else _keep


def mhb_gsum(_x, _codes, _g):
    """Sum rows by group code; code -1 is ignored."""
    _x = _x.reshape(len(_codes), -1)
    _out = np.zeros((_g, _x.shape[1]))
    _ok = _codes >= 0
    np.add.at(_out, _codes[_ok], _x[_ok])
    return _out
