# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2003-2025 David Roodman (original Stata/Mata xtabond2)
# Copyright (C) 2026 Manh Hoang-Ba (Python port)
"""GMM-style instrument matrix (port of _MakeGMMinsts)."""
import numpy as np


def mhb_ninst(_g, _T):
    """Port of _GMMinstPerBaseVar(); also clips the lag limits."""
    _full, _diffed = _g["full"], _g["diffed"]
    _lagmax = _T - 1 - int(_full and _diffed)
    _fwdmax = _T - 2 + int(_full)
    _a, _b = int(max(-_fwdmax, _g["lags"][0])), int(min(_lagmax, _g["lags"][1]))
    _g["lags"] = (_a, _b)
    if _g["collapse"]:
        return _b - _a + 1 + int(_g["extra"])
    if _a > 0 or _b <= 0:
        _n1, _n2 = ((_lagmax - _a + 1, _lagmax - _b) if _a >= 0
                    else (_fwdmax + _b + 1, _fwdmax + _a))
        _n = (_n1 * (_n1 + 1) - _n2 * (_n2 + 1)) // 2
    else:
        _n1, _n2 = _fwdmax + _a, _lagmax - _b
        _n = (_lagmax + 1) * (_fwdmax + 1) - (_n1 * (_n1 + 1) + _n2 * (_n2 + 1)) // 2
    return _n + _T - int(_diffed) if _g["extra"] else _n


def mhb_explode(_x):
    """(N, T, v) -> (N*T, T*v); column (s, v) is nonzero only at time s."""
    _N, _T, _v = _x.shape
    _out = np.zeros((_N, _T, _T, _v))
    for _t in range(_T):
        _out[:, _t, _t] = _x[:, _t]
    return _out.reshape(_N * _T, _T * _v)


def mhb_make_gmm(_groups, _N, _T, _nb, _j):
    """Literal port of _MakeGMMinsts(): rows stacked equation, panel, time."""
    _NT = _N * _T
    # spare columns: Mata under-counts some eq(level) sets with negative lags
    _spare = sum(_g["nvar"] * 2 * _T for _g in _groups)
    _Z = np.zeros((_nb * _NT, _j + _spare))
    _col = 0

    def mhb_wipe(_new, _zeros):
        """Zero rows that shift into the neighbouring panel."""
        _p = np.arange(_zeros * (_N - 1))
        _p = _p // _zeros * _T + _p % _zeros + _T - _zeros
        _new[_p[(_p >= 0) & (_p < len(_new))]] = 0

    for _g in _groups:
        _nv, _clp = _g["nvar"], _g["collapse"]
        _a, _b = _g["lags"]
        _full, _diffed = int(_g["full"]), int(_g["diffed"])
        _src = _g["base_all"][_diffed]
        if _a + _full > 0:
            _lo, _hi = 1 + _diffed, _NT - _a                  # 1-based, inclusive
        else:
            _lo, _hi = 2 - _full - _a, _NT
        _slo, _shi = _lo, _hi + _T - _NT                      # base time range
        _off = _full * _NT + _a
        for _lag in range(_a, _b + 1):
            _r0 = max(_lo, 1) - 1
            _c0, _c1 = (0, _nv) if _clp else ((max(_slo, 1) - 1) * _nv, max(_shi, 0) * _nv)
            _new = _src[_r0:_hi, _c0:_c1].copy()
            if _lag and _N > 1:
                mhb_wipe(_new, abs(_lag) + int(not _full and _lag < 0))
            _d0 = _r0 + _off
            _len = max(0, min(len(_new), len(_Z) - _d0))
            _Z[_d0:_d0 + _len, _col:_col + _new.shape[1]] = _new[:_len]
            _col += _new.shape[1]
            _off += 1
            if _lag >= 0:
                _hi -= 1
                _shi -= 0 if _clp else 1
            if _lag < 0 or (_lag == 0 and not _diffed):
                _lo -= 1
                _slo -= 0 if _clp else 1
        if _g["extra"]:           # extra levels instruments (the shift search in Mata never runs)
            if _a > 0:
                _lag = _a - 1
            elif _b > 0:
                _lag = 0
            else:
                _lag = _b - 1
            _lo, _hi = (1, _NT - _lag) if _lag >= 0 else (1 - _lag, _NT)
            _c0, _c1 = (0, _nv) if _clp else ((_lo - 1) * _nv, (_hi + _T - _NT) * _nv)
            _new = _g["base_all"][1][_lo - 1:_hi, _c0:_c1].copy()
            if _lag and _N > 1:
                mhb_wipe(_new, abs(_lag))
            _d0 = _lo - 1 + _lag + _NT
            _Z[_d0:_d0 + len(_new), _col:_col + _new.shape[1]] = _new
            _col += _new.shape[1]
    return _Z[:, :max(_j, _col)]
