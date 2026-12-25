# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2003-2025 David Roodman (original Stata/Mata xtabond2)
# Copyright (C) 2026 Manh Hoang-Ba (Python port)
"""Differences, orthogonal deviations and the H matrix."""
import numpy as np

from .varlist import mhb_shift


def mhb_diff(_x):
    """First difference within panel."""
    return _x - mhb_shift(_x, 1)


def mhb_orthog(_x, _complete, _forward=True):
    """Port of _Orthog(): forward (stored one period late) or backward deviations."""
    _xz = np.where(_complete, _x, 0.0)                  # NaN in complete rows propagates
    _v = _complete.astype(float)
    if _forward:
        _xz, _v = _xz[:, ::-1], _v[:, ::-1]
    _sum, _cnt = np.zeros(_x.shape), np.zeros(_x.shape)
    _sum[:, 1:] = np.cumsum(_xz[:, :-1], axis=1)
    _cnt[:, 1:] = np.cumsum(_v[:, :-1], axis=1)
    if _forward:
        _sum, _cnt = _sum[:, ::-1], _cnt[:, ::-1]
    with np.errstate(invalid="ignore", divide="ignore"):
        _dev = np.sqrt(1 - 1 / (_cnt + 1)) * (_x - _sum / _cnt)
    _dev[_cnt == 0] = np.nan
    if not _forward:
        return _dev
    _out = np.full(_x.shape, np.nan)
    _out[:, 1:] = _dev[:, :-1]
    return _out


def mhb_xform(_orthogonal, _T):
    """Transform matrix, rows = stored (transformed) time, columns = level time."""
    if not _orthogonal:
        _m = np.eye(_T) - np.eye(_T, k=-1)
        _m[0, 0] = 0
        return _m
    _m = np.zeros((_T, _T))
    for _t in range(1, _T):
        _n = _T - _t
        _c = np.sqrt(_n / (_n + 1))
        _m[_t, _t - 1] = _c
        _m[_t, _t:] = -_c / _n
    return _m


def mhb_H(_h, _orthogonal, _system, _T):
    """Port of _H()."""
    if _h == 1:
        return np.eye((1 + _system) * _T)
    _m = mhb_xform(_orthogonal, _T)
    if not _system:
        _out = _m @ _m.T
    else:
        _cross = _m if _h == 3 else np.zeros((_T, _T))
        _out = np.block([[_m @ _m.T, _cross], [_cross.T, np.eye(_T)]])
    _out[np.abs(_out) < 1e-13] = 0
    return _out
