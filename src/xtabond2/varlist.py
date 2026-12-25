# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2003-2025 David Roodman (original Stata/Mata xtabond2)
# Copyright (C) 2026 Manh Hoang-Ba (Python port)
"""Varlist expansion and time-series operators."""
import fnmatch
import itertools
import re

import numpy as np


def mhb_tokens(_text):
    """Split a varlist by spaces outside parentheses."""
    _out, _buf, _depth = [], "", 0
    for _c in _text:
        _depth += (_c == "(") - (_c == ")")
        if _c.isspace() and _depth == 0:
            if _buf:
                _out.append(_buf)
            _buf = ""
        else:
            _buf += _c
    if _buf:
        _out.append(_buf)
    return _out


def mhb_numlist(_text):
    """Stata-like numlist: '1', '0/2', '0 2'."""
    _out = []
    for _p in _text.replace(",", " ").split():
        if "/" in _p:
            _a, _b = map(int, _p.split("/"))
            _out += list(range(_a, _b + 1))
        else:
            _out.append(int(_p))
    return _out


def mhb_expand(_text, _columns):
    """Expand a varlist into [(name, ops, base, level)]; ops = [(op, n), ...], outer first."""
    _columns = [str(_c) for _c in _columns]
    _out = []
    for _tok in mhb_tokens(_text):
        _oplists, _rest = [], _tok
        while True:
            _m = re.match(r"^((?:[LDFldf](?:\d+|\([^)]*\))?)+)\.(.+)$", _rest)
            if not _m:
                break
            for _op, mhb_fmt in re.findall(r"([LDFldf])(\d+|\([^)]*\))?", _m.group(1)):
                _vals = mhb_numlist(mhb_fmt.strip("()")) if mhb_fmt else [1]
                _oplists.append([(_op.upper(), _v) for _v in _vals])
            _rest = _m.group(2)
        if _rest.startswith("(") and _rest.endswith(")"):
            _inner = mhb_expand(_rest[1:-1], _columns)
        elif _rest.startswith("i."):
            _inner = [(_rest, [], _rest[2:], "fv")]
        elif any(_c in _rest for _c in "*?"):
            _inner = [(_c, [], _c, None) for _c in _columns if fnmatch.fnmatchcase(_c, _rest)]
        elif "-" in _rest and _rest not in _columns:
            _a, _b = _rest.split("-", 1)
            _inner = [(_c, [], _c, None)
                      for _c in _columns[_columns.index(_a):_columns.index(_b) + 1]]
        else:
            _inner = [(_rest, [], _rest, None)]
        if not _inner:
            raise ValueError(f"no variables match '{_tok}'")
        for _name, _ops, _base, _lev in _inner:
            if _lev != "fv" and _base not in _columns:
                raise ValueError(f"variable '{_base}' not found")
            for _combo in itertools.product(*_oplists):
                _all = [_o for _o in _combo if _o[1] != 0] + _ops
                _prefix = "".join(_o + (str(_n) if _n != 1 else "") for _o, _n in _all)
                _label = f"{_prefix}.{_base}" if _prefix else _base
                _out.append((_label, _all, _base, _lev))
    return _out


def mhb_shift(_x, _n):
    """Lag (n>0) or lead (n<0) along the time axis of an (N, T) array."""
    _out = np.full(_x.shape, np.nan)
    _t = _x.shape[1]
    if abs(_n) >= _t:
        return _out
    if _n >= 0:
        _out[:, _n:] = _x[:, :_t - _n]
    else:
        _out[:, :_t + _n] = _x[:, -_n:]
    return _out


def mhb_ts(_x, _ops):
    """Apply time-series operators, inner first."""
    for _op, _n in reversed(_ops):
        if _op == "L":
            _x = mhb_shift(_x, _n)
        elif _op == "F":
            _x = mhb_shift(_x, -_n)
        else:
            for _ in range(_n):
                _x = _x - mhb_shift(_x, 1)
    return _x
