# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2003-2025 David Roodman (original Stata/Mata xtabond2)
# Copyright (C) 2026 Manh Hoang-Ba (Python port)
"""Long panel data to (N, T) grids."""
import re

import numpy as np
import pandas as pd

from .varlist import mhb_expand, mhb_tokens, mhb_ts


class mhb_Panel:
    """Map long data to (N, T) grids."""

    def __init__(self, _data, ivar, tvar, delta=None):
        if _data[tvar].isna().any():
            raise ValueError(f"Missing values in time variable ({tvar}).")
        _ok = _data[ivar].notna().to_numpy()
        self.data, self.ok = _data, _ok
        _i, self.ids = pd.factorize(_data[ivar][_ok], sort=True)
        _t = _data[tvar][_ok].to_numpy(dtype=float)
        _steps = np.diff(np.unique(_t))
        self.delta = delta or (_steps.min() if len(_steps) else 1)
        self.tmin = _t.min()
        _pos = (_t - self.tmin) / self.delta
        if not np.allclose(_pos, np.round(_pos)):
            raise ValueError("time values are not multiples of delta")
        self.i = _i
        self.t = np.round(_pos).astype(int)
        self.N, self.T = len(self.ids), self.t.max() + 1
        if pd.MultiIndex.from_arrays([self.i, self.t]).duplicated().any():
            raise ValueError("repeated time values within panel")

    def grid(self, _values):
        _out = np.full((self.N, self.T), np.nan)
        _out[self.i, self.t] = np.asarray(_values, dtype=float)[self.ok]
        return _out

    def var(self, _spec):
        """Evaluate one expanded term (name, ops, base, level)."""
        _name, _ops, _base, _lev = _spec
        _col = self.data[_base]
        if _lev == ("base",):                             # omitted factor level
            _col = _col * 0
        elif isinstance(_lev, tuple):                     # continuous interaction
            _col = _col * self.data[_lev[1]]
        elif _lev is not None:
            _col = (_col == _lev).astype(float).where(_col.notna())
        return mhb_ts(self.grid(_col.to_numpy(dtype=float, na_value=np.nan)), _ops)

    def specs(self, _text):
        """Expand varlist, including i.var factor terms."""
        _out = []
        _terms = []
        for _tok in mhb_tokens(_text):
            if "#" not in _tok:
                _terms += mhb_expand(_tok, self.data.columns)
                continue
            _parts = [_p[2:] if _p.startswith("c.") else _p for _p in re.split("#+", _tok)]
            if len(_parts) != 2 or any(_p not in self.data.columns for _p in _parts):
                raise ValueError(f"only two-way continuous interactions are supported: '{_tok}'")
            _a, _b = _parts
            if "##" in _tok:
                _terms += [(_a, [], _a, None), (_b, [], _b, None)]
            _terms.append((f"c.{_a}#c.{_b}", [], _a, ("x", _b)))
        for _name, _ops, _base, _lev in _terms:
            if isinstance(_lev, tuple):
                _out.append((_name, _ops, _base, _lev))
                continue
            if _lev != "fv":
                _out.append((_name, _ops, _base, None))
                continue
            _levels = np.sort(self.data[_base].dropna().unique())
            _prefix = "".join(_o + (str(_n) if _n != 1 else "") for _o, _n in _ops)
            for _v in _levels:
                _value = f"{_v:g}" if isinstance(_v, (float, np.floating)) else str(_v)
                _base_lev = _v == _levels[0]
                _value += "b" if _base_lev else ""
                _label = f"{_prefix}.{_value}.{_base}" if _prefix else f"{_value}.{_base}"
                _out.append((_label, _ops, _base, ("base",) if _base_lev else _v))
        return _out
