# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2003-2025 David Roodman (original Stata/Mata xtabond2)
# Copyright (C) 2026 Manh Hoang-Ba (Python port)
"""Difference and system GMM estimator (port of xtabond2.mata)."""
import itertools

import numpy as np
import pandas as pd
from scipy import stats

from .instruments import mhb_explode, mhb_make_gmm, mhb_ninst
from .linalg import mhb_gsum, mhb_rmcoll, mhb_syminv
from .options import gmm, iv
from .panel import mhb_Panel
from .results import XTAbond2Results, mhb_ivlabel
from .transforms import mhb_H, mhb_diff, mhb_orthog, mhb_xform
from .varlist import mhb_shift


_EQ_FLAG = {"level": 0, "diff": 1, "both": 2}


def xtabond2(data, varlist, ivar, tvar, gmmstyle=(), ivstyle=(), *, twostep=False,
             robust=False, cluster=None, noconstant=False, noleveleq=False,
             orthogonal=False, small=False, h=3, artests=2, arlevels=False,
             nodiffsargan=False, pca=False, components=None, weights=None,
             wtype="aweight", subset=None, level=95, delta=None):
    """Difference / system GMM. 'varlist' = depvar followed by all regressors."""
    _gmms = [gmmstyle] if isinstance(gmmstyle, gmm) else list(gmmstyle)
    _ivs = [ivstyle] if isinstance(ivstyle, iv) else list(ivstyle)
    _clvars = cluster.split() if isinstance(cluster, str) else list(cluster or [])
    _sys = not noleveleq
    if h not in (1, 2, 3):
        raise ValueError(f"h({h}) invalid.")
    if arlevels and not _sys:
        raise ValueError("arlevels option invalid for difference GMM estimation.")
    if wtype not in ("aweight", "pweight", "fweight"):
        raise ValueError("wtype must be aweight, pweight or fweight")
    for _o in _gmms + _ivs:
        if _o.equation not in _EQ_FLAG:
            raise ValueError(f"equation({_o.equation}) invalid.")
        if _o.passthru and _o.equation == "both" and _sys:
            raise ValueError("passthru not valid with equation(both) in system GMM.")
    _steps = 2 if twostep else 1
    _robust = bool(_clvars or robust or (weights and wtype == "pweight" and _steps == 1))
    _onestep_nr = _steps == 1 and not _robust
    _notes = []

    # ----- sample marker (marksample): complete level observations
    _rowok = data[ivar].notna().to_numpy() & (
        np.ones(len(data), bool) if subset is None else np.asarray(subset, bool))
    _pn = mhb_Panel(data, ivar, tvar, delta)
    _specs = _pn.specs(varlist)
    _mark = _pn.grid(_rowok) == 1
    for _s in _specs:
        _mark &= ~np.isnan(_pn.var(_s))
    if weights:
        _wg = _pn.grid(data[weights])
        _mark &= np.nan_to_num(_wg) > 0
    if not _mark.any():
        raise ValueError("No observations.")

    # keep only panels with a marked observation, then rebuild the grid
    _anyrow = np.zeros(len(data), bool)
    _anyrow[_pn.ok] = _mark.any(axis=1)[_pn.i]
    _sub = data.loc[_anyrow]
    _pn2 = mhb_Panel(_sub, ivar, tvar, _pn.delta)
    _marksub = np.zeros(len(data), bool)
    _marksub[_pn.ok] = _mark[_pn.i, _pn.t]
    _mark = _pn2.grid(_marksub[_anyrow]) == 1
    _full_data, _pn = data, _pn2
    _N, _T = _pn.N, _pn.T
    _NT, _nb = _N * _T, 1 + int(_sys)        # blocks: 0 transformed, 1 levels
    _lev = _nb - 1                           # block of the main equation
    _M = _nb * _T

    _depspec, _xspecs = _specs[0], _specs[1:]
    _yl = _pn.var(_depspec)
    _xl = [_pn.var(_s) for _s in _xspecs]
    _names = [_s[0] for _s in _xspecs]
    _consopt = _sys and not noconstant
    if _consopt:
        _names = _names + ["_cons"]
        _xl = _xl + [np.ones((_N, _T))]
    elif not _xl:
        raise ValueError("No regressors.")

    _complete = ~np.isnan(_yl)
    for _x in _xl:
        _complete &= ~np.isnan(_x)

    # ----- parse IV options (linked list in Mata: last option first, constant last)
    _ivlist = []
    for _o in _ivs:
        _flag = _EQ_FLAG[_o.equation]
        if not _sys and _flag == 0:
            _notes.append("Instruments for levels equations only ignored since noleveleq specified.")
            continue
        _sp = _pn.specs(_o.varlist)
        _bases = [_pn.var(_s) for _s in _sp]
        if not _o.mz:
            for _x in _bases:
                _complete &= ~np.isnan(_x)
        _ivlist.insert(0, dict(names=[_s[0] for _s in _sp], vars=" ".join(_s[0] for _s in _sp),
                               eq=_flag, passthru=_o.passthru, mz=_o.mz, base=_bases, opt=_o))
    if _consopt:
        _ivlist.append(dict(names=["_cons"], vars="_cons", eq=0, passthru=False, mz=False,
                            base=[np.ones((_N, _T))], opt=None))

    # ----- parse GMM options
    _gmmlist, _order = [], []
    for _o in _gmms:
        _flag = _EQ_FLAG[_o.equation]
        if _o.orthogonal and not orthogonal and _flag:
            _notes.append("Warning: backward-orthogonal-deviations are usually not valid unless "
                          "orthogonal is also specified.")
        _split = _o.split and _flag == 2 and _sys
        if _o.split and not _split:
            _notes.append("Warning: split has no effect.")
        if not _sys and _flag == 0:
            _notes.append("Instruments for levels equations only ignored since noleveleq specified.")
            continue
        _a, _b = _o.laglimits
        mhb_missing = lambda _v: _v is None or (isinstance(_v, float) and np.isnan(_v))
        _a = 1 if mhb_missing(_a) else int(_a)
        _b = np.inf if mhb_missing(_b) else int(_b)
        if _a > _b:
            _a, _b = _b, _a
        _sp = _pn.specs(_o.varlist)
        _vars = " ".join(_s[0] for _s in _sp)
        _label = f"gmm({_vars},"
        _label += " collapse" * _o.collapse + " passthru" * _o.passthru + " orthogonal" * _o.orthogonal
        if _split:
            _flag = 1
        else:
            if _flag != 2:
                _label += f" eq({'diff' if _flag else 'level'})"
            _label += f" lag({_a} {'.' if np.isinf(_b) else _b})"
        _base = np.stack([_pn.var(_s) for _s in _sp], axis=2)
        _pb = (np.stack([mhb_orthog(_base[:, :, _v], _complete, False)
                         for _v in range(len(_sp))], axis=2) if _o.orthogonal else _base)
        _dbase = np.stack([mhb_diff(_base[:, :, _v]) for _v in range(len(_sp))], axis=2)
        mhb_pack = ((lambda _x: np.nan_to_num(_x).reshape(_NT, -1)) if _o.collapse
                 else (lambda _x: mhb_explode(np.nan_to_num(_x))))
        _g = dict(vars=_vars, nvar=len(_sp), collapse=_o.collapse, passthru=_o.passthru,
                  orthogonal=_o.orthogonal, eq=_flag, lags=(_a, _b),
                  extra=_flag == 2 and _sys, base_all=[mhb_pack(_pb)])
        if _sys or not (_flag or _o.passthru):
            _g["base_all"].append(mhb_pack(_dbase))
        _parts = []
        for _step in range(int(_split), -1, -1):
            _g["full"] = not _g["eq"]
            _g["diffed"] = not (_g["eq"] or _o.passthru)
            _g["numinsts"] = _g["nvar"] * mhb_ninst(_g, _T)
            if _split:
                _a0, _b0 = _g["lags"]
                _label += (f" eq({'diff' if _g['eq'] else 'level'}) lag({_a0} "
                           f"{'.' if np.isinf(_b0) else _b0})")
            _label += ")"
            _g["label"] = _label
            _parts.append(_g)
            if _split and _step:
                _g = dict(_g, eq=0, lags=(_g["lags"][0] - 1,) * 2)
        _order = _order + _parts                  # display order: command order
        _gmmlist = _parts[::-1] + _gmmlist        # Mata list order (levels part first)
    _jgmm = sum(_g["numinsts"] for _g in _gmmlist)
    _pca = bool(pca and _jgmm)

    # ----- stacked data, shape (blocks, N, T)
    def mhb_xf(_x):
        return mhb_orthog(_x, _complete) if orthogonal else mhb_diff(_x)

    _Xg = np.stack([np.stack([mhb_xf(_x) for _x in _xl], axis=2)]
                   + ([np.stack(_xl, axis=2)] if _sys else []))
    _Yg = np.stack([mhb_xf(_yl)] + ([_yl] if _sys else []))
    _Ivg = []
    for _v in _ivlist:
        for _x in _v["base"]:
            _col = np.zeros((_nb, _N, _T))
            if _v["eq"]:
                _col[0] = _x if _v["passthru"] else mhb_xf(_x)
            if _sys and _v["eq"] != 1:
                _col[1] = _x
            _Ivg.append(np.nan_to_num(_col) if _v["mz"] else _col)
    _Ivg = np.stack(_Ivg, axis=3) if _Ivg else np.zeros((_nb, _N, _T, 0))
    _jiv = _Ivg.shape[3]

    _touse = np.zeros((_nb, _N, _T), bool)
    _touse[0] = (mhb_shift(_mark.astype(float), 1) == 1) if orthogonal else _mark
    if _sys:
        _touse[1] = _mark
    _wt0 = None
    _w3 = np.ones((_nb, _N, _T))
    if weights:
        _wt0 = _pn.grid(_sub[weights])
        _w3 = np.stack([_wt0] * _nb)
        _touse &= ~np.isnan(_w3)
    _touse &= ~(np.isnan(_Ivg).any(axis=3) | np.isnan(_Xg).any(axis=3) | np.isnan(_Yg))

    _Y = np.where(_touse, np.nan_to_num(_Yg), 0.0).ravel()
    _X = np.where(_touse[..., None], np.nan_to_num(_Xg), 0.0).reshape(_nb * _NT, -1)
    _Ziv = np.where(_touse[..., None], np.nan_to_num(_Ivg), 0.0).reshape(_nb * _NT, _jiv)
    _t1 = _touse.ravel()

    _keep = mhb_rmcoll(_X, _consopt)
    _notes += [f"{_names[_c]} dropped due to collinearity" for _c in range(len(_names))
               if _c not in _keep]
    _k = len(_keep)
    if _k == 0:
        raise ValueError("No regressors.")
    _names = [_names[_c] for _c in _keep]
    _X = _X[:, _keep]

    # ----- counts and weights
    _cnt = _touse[_lev].sum(axis=1)
    _Nobs = int(_cnt.sum())
    _Neff = _Nobs
    _NG = int((_cnt > 0).sum())
    if _Nobs == 0:
        raise ValueError("No observations.")
    _ntr = int(_touse[0].sum())
    _wt = np.where(_t1, np.nan_to_num(_w3.ravel()), 0.0)
    _sumw = None
    _wttot = _ntr if (_sys and h > 1) else _Nobs
    if weights:
        _sumw = float(_wt[-_NT:].sum())
        if wtype == "fweight":
            _chg = np.where(_touse[_lev], mhb_diff(_wt0), 0.0)
            if np.nansum(np.abs(_chg)) > 1e-6:
                raise ValueError("Frequency weights must be constant over time.")
            _Nobs = int(round(_sumw))
            if _onestep_nr:
                _Neff = _Nobs
            if _sys and h > 1:
                _wttot = float(_wt[:_NT].sum())
            else:
                _wt = _wt * (_Neff / _sumw)
                _wttot = _Neff
        else:
            _wt = _wt * (_Nobs / _sumw)
            _wttot = _ntr if (_sys and h > 1) else _Nobs
        _X, _Y = _X * _wt[:, None], _Y * _wt
    else:
        _wt = _t1.astype(float)

    # ----- GMM instruments (and principal components)
    _Zg = mhb_make_gmm(_gmmlist, _N, _T, _nb, _jgmm)
    _Zg[~_t1] = 0
    _jgmm = _Zg.shape[1]
    _pcainfo = None
    if _pca:
        _Zg = _Zg[:, (_Zg != 0).any(axis=0)]
        _npcacols = _Zg.shape[1]
        _wc = _wt[_t1]
        _zs = _Zg[_t1]
        _zc = _zs - (_wc @ _zs) / _wc.sum()
        _cov = (_zc * _wc[:, None]).T @ _zc
        _sd = np.sqrt(np.diag(_cov))
        _sd[_sd == 0] = 1.0
        _S0 = _cov / np.outer(_sd, _sd)
        _val, _vec = np.linalg.eigh(_S0)
        _val, _vec = _val[::-1], _vec[:, ::-1]
        _val[np.abs(_val) < 1e-12] = 0
        _nc = (min(components, _Zg.shape[1]) if components
               else max(int((_val > .999999).sum()), _k - _jiv))
        _inv, _ = mhb_syminv(_S0)
        _dd = np.sqrt(np.abs(np.diag(_inv)))
        _dd[_dd == 0] = 1.0
        _part = _inv / np.outer(_dd, _dd)
        _low = np.tril_indices(len(_S0), -1)
        _r2 = (_S0[_low] ** 2).sum()
        _pcainfo = dict(components=_nc, kmo=1 / (1 + (_part[_low] ** 2).sum() / _r2),
                        pcaR2=_val[:_nc].sum() / len(_val), eigenvalues=_val,
                        eigenvectors=_vec)
        _Zg = _Zg @ _vec[:, :_nc]
        _jgmm = _nc

    _j = _jiv + _jgmm
    if _j < _k:
        raise ValueError("Equation not identified. Regressors outnumber instruments.")

    # reorder rows to panel, equation, time
    _order_rows = np.arange(_nb * _NT).reshape(_nb, _N, _T).transpose(1, 0, 2).ravel()
    _Z = np.hstack([_Ziv, _Zg])[_order_rows]
    _X, _Y, _wt = _X[_order_rows], _Y[_order_rows], _wt[_order_rows]
    _t1 = _t1[_order_rows]
    _rb = np.tile(np.repeat(np.arange(_nb), _T), _N)
    _ri = np.repeat(np.arange(_N), _M)
    _rt = np.tile(np.arange(_T), _nb * _N)
    _cells = _ri * _T + _rt
    _main = _rb == _lev

    # ----- clusters: (cell codes, n groups, sign, small-sample factor)
    _clusters = []
    if _clvars:
        _vals = []
        for _c in _clvars:
            _codes = pd.factorize(_sub[_c], use_na_sentinel=False)[0].astype(float)
            _vals.append(np.nan_to_num(_pn.grid(_codes), nan=-1).astype(int))
        _flat = _mark.ravel()
        for _r in range(1, len(_vals) + 1):
            for _set in itertools.combinations(range(len(_vals)), _r):
                _key = np.column_stack([_vals[_q].ravel()[_flat] for _q in _set])
                _u, _inv_c = np.unique(_key, axis=0, return_inverse=True)
                _codes = np.full(_NT, -1)
                _codes[_flat] = np.asarray(_inv_c).ravel()
                _G = len(_u)
                _clusters.append((_codes, _G, (-1) ** (_r + 1),
                                  _G / (_G - 1) if small else 1.0))
    _panel = [(np.repeat(np.arange(_N), _T), _N, 1, 1.0)]
    _clus = _clusters or _panel
    _MinN = min(_c[1] for _c in _clus)

    def mhb_meat(_scores):
        """Signed sum of clustered outer products."""
        _out = 0.0
        for _codes, _G, _sign, _adj in _clus:
            _sg = mhb_gsum(_scores, _codes[_cells], _G)
            _out = _out + _sign * _adj * (_sg.T @ _sg)
        return _out

    def mhb_quad(_z, _r, _hm):
        """Sum over panels of z_i' H r_i."""
        _zp = _z.reshape(_N, _M, -1)
        _rp = _r.reshape(_N, _M, -1)
        return np.einsum("ntp,ntq->pq", _zp, np.matmul(_hm, _rp), optimize=True)

    # ----- step one
    _H = mhb_H(h, orthogonal, _sys, _T)
    _ZX, _ZY = _Z.T @ _X, _Z.T @ _Y
    _sw = np.sqrt(_wt)[:, None] if weights else 1.0
    _S = mhb_quad(_Z * _sw, _Z * _sw, _H)

    def mhb_gmm(_Sm):
        """Weighting matrix, V and b for moment covariance Sm."""
        _A, _ = mhb_syminv(_Sm)
        _V, _ = mhb_syminv(_ZX.T @ _A @ _ZX)
        return _A, _V, _V @ (_ZX.T @ _A) @ _ZY

    _A1, _V1, _b1 = mhb_gmm(_S)
    _e1 = _Y - _X @ _b1
    _erow = _rb == (_lev if h == 1 else 0)

    def mhb_sig2(_e):
        _u = _e / np.where(_wt > 0, np.sqrt(_wt), np.inf) if weights else _e
        return float((_u[_erow] ** 2).sum() / (2 - int(orthogonal or h == 1)) / _wttot)

    _sig2 = mhb_sig2(_e1)
    _sig2_1 = _sig2
    _A1, _V1 = _A1 / _sig2, _V1 * _sig2
    _drop1 = mhb_syminv(_S)[1]
    _j0 = _j - int(_drop1.sum())
    if _j0 > _NG:
        _notes.append("Warning: Number of instruments may be large relative to number of observations.")
    _ze1 = _Z.T @ _e1
    _sargan = float(_ze1 @ _A1 @ _ze1)
    _sar_df = _j0 - _k

    _A2 = _V2 = _b2 = _hansen = _V1r = _V2r = None
    _b, _e, _A, _V = _b1, _e1, _A1, _V1
    if _onestep_nr:
        _S = _S * _sig2
    else:
        _scores = _Z * _e1[:, None]
        _S = mhb_meat(_scores)
        if _robust:
            _VXZA = _V1 @ _ZX.T @ _A1
            _V1r = _VXZA @ _S @ _VXZA.T
        _A2, _V2, _b2 = mhb_gmm(_S)
        if mhb_syminv(_S)[1].any():
            _notes.append("Warning: Two-step estimated covariance matrix of moments is singular.")
            _notes.append("  Using a generalized inverse to calculate "
                          + ("optimal weighting matrix for two-step estimation." if _steps == 2
                             else "robust weighting matrix for Hansen test."))
            if not nodiffsargan:
                _notes.append("  Difference-in-Sargan/Hansen statistics may be negative.")
        _e2 = _Y - _X @ _b2
        _ze2 = _Z.T @ _e2
        _a2ze = _A2 @ _ze2
        _hansen = float(_ze2 @ _a2ze)
        if _steps == 2:
            _sig2 = mhb_sig2(_e2)
            _b, _e, _A, _V = _b2, _e2, _A2, _V2
            if _robust:      # Windmeijer finite-sample correction
                _D = 0.0
                _za = _Z @ _a2ze
                for _codes, _G, _sign, _adj in _clus:
                    _cr = _codes[_cells]
                    _sg = mhb_gsum(_scores, _cr, _G)
                    _s = np.where(_cr >= 0, (_sg @ _a2ze)[_cr], 0.0)
                    _D = _D + _sign * _adj * ((_Z * _s[:, None]).T @ _X
                                              + _sg.T @ mhb_gsum(_za[:, None] * _X, _cr, _G))
                _D = _V2 @ _ZX.T @ _A2 @ _D
                _V2r = _V2 + _D @ _V1r @ _D.T + 2 * _D @ _V2
    _Vrob = (_V1r if _steps == 1 else _V2r) if _robust else None
    _Vuse = _V if _Vrob is None else (_Vrob + _Vrob.T) / 2
    _m2 = -2 * _V @ _ZX.T @ _A
    _Vrep = (_Vuse + _Vuse.T) / 2

    # ----- small-sample correction
    if small:
        _tmp = _wttot / (_wttot - _k)
        if _onestep_nr:
            _Vrep = _Vrep * _tmp
        elif _clusters:
            _Vrep = _Vrep * (_Nobs - 1) / (_Nobs - _k)
        else:
            _Vrep = _Vrep * (_Nobs - 1) / (_Nobs - _k) * _NG / (_NG - 1)
        _sig2 = _sig2 * _tmp

    # ----- model test
    _Xm = _X[_main]
    _df_m = int(np.linalg.matrix_rank(_Xm)) - int(_consopt)
    if not _consopt:     # constant may still lie in the column space
        _iota = _t1[_main].astype(float)
        _xi = _Xm.T @ _iota
        _fit = _xi @ mhb_syminv(_X.T @ _X)[0] @ _xi
        if abs(_fit - _iota.sum()) / (abs(_iota.sum()) + 1) < 2.2e-16 * len(_Xm):
            _df_m -= 1
    _noDF = bool(weights) and not _t1.all()        # xtabond2 reports chi2(.) here
    _df_r = _chi2 = _chi2p = _F = _Fp = None
    if small:
        _df_r = (_Neff - _df_m if _onestep_nr else (_MinN if _clusters else _NG)) if _df_m else (
            _Neff if _onestep_nr else (_MinN if _clusters else _NG))
        _df_r -= int(_consopt)
        if _noDF and _onestep_nr:
            _df_r = None
    if _df_m:
        _wald = float(_b @ mhb_syminv(_Vrep)[0] @ _b)      # all coefficients, as in Mata
        if _noDF:
            _chi2 = None if small else _wald
        elif small:
            _F = _wald / _df_m
            _Fp = stats.f.sf(_F, _df_m, _df_r)
        else:
            _chi2, _chi2p = _wald, stats.chi2.sf(_wald, _df_m)

    # ----- difference-in-Sargan/Hansen tests
    _diff = []
    if not nodiffsargan and not _pca:
        _groups, _start, _levinst = [], {}, []
        _pos = _jiv
        for _g in _gmmlist:
            _start[id(_g)] = list(range(_pos, _pos + _g["numinsts"]))
            if _sys and not _g["full"]:     # difference-equation instruments
                _n = _g["numinsts"] - ((1 if _g["collapse"] else _T - _g["diffed"]) * _g["nvar"]
                                       if _g["extra"] else 0)
                _levinst += list(range(_pos, _pos + max(_n, 0)))
            _pos += _g["numinsts"]
        if _sys and _gmmlist:
            _groups.append(("GMM instruments for levels",
                            sorted(set(range(_jiv, _j)) - set(_levinst))))
        _groups += [(_g["label"], _start[id(_g)]) for _g in _order]
        _pos, _ivpos = 0, {}
        for _v in _ivlist:
            _ivpos[id(_v)] = list(range(_pos, _pos + len(_v["base"])))
            _pos += len(_v["base"])
        _groups += [(mhb_ivlabel(_v), _ivpos[id(_v)]) for _v in _ivlist[::-1]
                    if _v["opt"] is not None]
        _a1d = np.diag(_A1)
        _full = _sargan if _hansen is None else _hansen
        _nv2 = 0 if _V2 is None else int((np.diag(_V2) == 0).sum())
        _nvr = int((np.diag(_V1r if (_robust and _steps == 1) else _V) == 0).sum())
        for _label, _cols in _groups:
            _rest = np.setdiff1d(np.arange(_j), _cols)
            _nother = int((_a1d[_rest] != 0).sum())
            if not (_k <= _nother < _j0):
                continue
            _ix = np.ix_(_rest, _rest)
            _App = mhb_syminv(_S[_ix])[0]
            _XZA = _ZX[_rest].T @ _App
            _Vr, _ = mhb_syminv(_XZA @ _ZX[_rest])
            if int((np.diag(_Vr) == 0).sum()) != _nvr:
                continue
            _zed = _Z[:, _rest].T @ (_Y - _X @ (_Vr @ (_XZA @ _ZY[_rest])))
            _jx = float(_zed @ _App @ _zed)
            _dfd = _j0 - _nother - _nv2
            if _dfd <= 0:
                continue
            _dfx = _sar_df - _dfd
            _diff.append(dict(group=_label, excl=_jx, excl_df=_dfx,
                              excl_p=stats.chi2.sf(_jx, _dfx) if _dfx > 0 else np.nan,
                              diff=_full - _jx, diff_df=_dfd,
                              diff_p=stats.chi2.sf(max(_full - _jx, 0), _dfd)))

    # ----- Arellano-Bond AR tests
    _bar = 1 if arlevels else 0
    _sel = _rb == _bar
    _w0 = np.ones((_N, _T)) if _wt0 is None else _wt0
    if orthogonal and not arlevels:      # tests use differenced residuals
        _dy = mhb_diff(_yl)
        _dX = np.stack([mhb_diff(_xl[_c]) for _c in _keep], axis=2)
        _el = _dy - _dX @ _b
        _dX = np.where(np.isfinite(_el)[:, :, None], _dX, np.nan)
        _Xar = _dX * _w0[:, :, None] if weights else _dX
        _ear = _el * _w0 if weights else _el
        _lagsrc = _el
    else:
        _ear = _e[_sel].reshape(_N, _T)
        _Xar = _X[_sel].reshape(_N, _T, _k)
        with np.errstate(invalid="ignore", divide="ignore"):
            _lagsrc = _ear / _w0 if weights else _ear
    _Xar = np.nan_to_num(_Xar)
    mhb_zz = lambda _x: np.where(np.isfinite(_x), _x, 0.0)
    _ear, _lagsrc = mhb_zz(_ear), mhb_zz(_lagsrc)
    _ar, _wl = [], _lagsrc
    for _l in range(1, artests + 1):
        _wl = np.nan_to_num(mhb_shift(_wl, 1))
        _sumwwl = (_ear * _wl).sum(axis=1)
        if not _sumwwl.any():
            _ar.append((np.nan, np.nan))
            continue
        if _onestep_nr:
            _Har = mhb_H(1 if arlevels else h, False, False, _T) * _sig2
            if h == 1:
                _psi = np.eye(_T) * _sig2
            else:
                _psi = mhb_xform(orthogonal, _T) @ mhb_xform(False, _T).T * _sig2
            _wli = _wl * _touse[_bar]
            _wwt = _wt[_rb == 0].reshape(_N, _T) * _wli if weights else _wli
            _whw = float((_wli * (_wwt @ _Har)).sum())
            _u = np.zeros((_N, _nb, _T))
            _u[:, _bar] = _wwt @ _psi.T
            _zhw = _Z.T @ _u.ravel()
        else:
            _whw = float((_sumwwl ** 2).sum())
            _zhw = _Z.T @ (_e * np.repeat(_sumwwl, _M))
        _tv = np.einsum("nt,ntk->k", _wl, _Xar)
        _d = _whw + _tv @ (_m2 @ _zhw + _Vuse @ _tv)
        _zar = _sumwwl.sum() / np.sqrt(_d) if _d > 0 else np.nan
        _ar.append((_zar, 2 * stats.norm.sf(abs(_zar))))

    # ----- sample marker and output
    _gmin, _gmax = int(_cnt.min()), int(_cnt.max())
    if _pca:                                  # quirk: Mata reuses tmp for min/max
        _gmin = _gmax = _npcacols
    if _noDF:
        _df_m = None
    _smp = np.zeros(len(data), bool)
    _tmpflag = np.zeros(len(_sub), bool)
    _tmpflag[_pn.ok] = _touse[_lev][_pn.i, _pn.t]
    _smp[_anyrow] = _tmpflag
    _rows = np.flatnonzero(_t1)

    return XTAbond2Results(
        params=pd.Series(_b, index=_names), cov=pd.DataFrame(_Vrep, index=_names, columns=_names),
        depvar=_depspec[0], ivar=ivar, tvar=tvar, level=level, small=small, twostep=twostep,
        robust=_robust, clustvars=_clvars, N_clust=[_c[1] for _c in _clusters[:len(_clvars)]],
        esttype="system" if _sys else "difference",
        transform="orthogonal deviations" if orthogonal else "first differences",
        artype="levels" if arlevels else "first differences",
        N=_Nobs, N_g=_NG, j=_j0, j0=_j, g_min=_gmin, g_max=_gmax,
        g_avg=_Nobs / _NG, df_m=_df_m, df_r=_df_r, F=_F, F_p=_Fp, chi2=_chi2, chi2p=_chi2p,
        sig2=_sig2, sigma=np.sqrt(_sig2), h=h, sargan=_sargan, sar_df=_sar_df,
        sarganp=stats.chi2.sf(_sargan, _sar_df) if _sar_df > 0 else np.nan,
        hansen=_hansen, hansen_df=_sar_df,
        hansenp=(stats.chi2.sf(_hansen, _sar_df) if (_sar_df > 0 and _hansen is not None)
                 else np.nan),
        ar=_ar, diffsargan=pd.DataFrame(_diff), pca=_pcainfo, notes=_notes,
        gmminfo=_gmmlist, ivinfo=_ivlist, sample=pd.Series(_smp, index=data.index),
        sum_weights=_sumw, X=_X[_rows], Y=_Y[_rows], Z=_Z[_rows], H=_H * _sig2_1 if _onestep_nr else _H, A1=_A1, A2=_A2,
        ideqt=pd.DataFrame({ivar: _pn.ids[_ri[_rows]], "eq": _rb[_rows] if _sys else 0,
                            tvar: _pn.tmin + _rt[_rows] * _pn.delta}),
        _data=_full_data, _xspecs=[_s for _s in _xspecs if _s[0] in _names], _depspec=_depspec,
        _delta=_pn.delta)
