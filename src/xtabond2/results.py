# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2003-2025 David Roodman (original Stata/Mata xtabond2)
# Copyright (C) 2026 Manh Hoang-Ba (Python port)
"""Results object and text output."""
import numpy as np
import pandas as pd
from scipy import stats

from .panel import mhb_Panel
from .varlist import mhb_shift


def mhb_ivlabel(_v):
    """Option text of an iv() group, as built in Mata."""
    _s = "iv(" + _v["vars"]
    if _v["mz"] or _v["passthru"] or _v["eq"] != 2:
        _s += "," + " passthru" * _v["passthru"] + " mz" * _v["mz"]
        if _v["eq"] != 2:
            _s += f" eq({'diff' if _v['eq'] else 'level'})"
    return _s + ")"


def mhb_wrap(_line, _width=74):
    """Word wrap like Stata's 'piece'."""
    _out, _buf = [], ""
    for _word in _line.split(" "):
        if _buf and len(_buf) + len(_word) + 1 > _width:
            _out.append(_buf)
            _buf = _word
        else:
            _buf = f"{_buf} {_word}".strip()
    return ["    " + _p for _p in _out + [_buf]]


# ---------------------------------------------------------------- results
class XTAbond2Results:
    """Estimation results; attribute names follow the e() returns."""

    def __init__(self, **_kw):
        self.__dict__.update(_kw)

    @property
    def bse(self):
        with np.errstate(invalid="ignore"):    # NaN if multiway V is not PSD
            return pd.Series(np.sqrt(np.diag(self.cov)), index=self.params.index)

    @property
    def tvalues(self):
        return self.params / self.bse

    @property
    def pvalues(self):
        _a = np.abs(self.tvalues.to_numpy())
        _p = stats.t.sf(_a, self.df_r) if (self.small and self.df_r) else stats.norm.sf(_a)
        return pd.Series(2 * _p, index=self.params.index)

    def conf_int(self, level=None):
        _q = 0.5 + (level or self.level) / 200
        _c = stats.t.ppf(_q, self.df_r) if (self.small and self.df_r) else stats.norm.ppf(_q)
        return pd.DataFrame({"lower": self.params - _c * self.bse,
                             "upper": self.params + _c * self.bse})

    def predict(self, data=None, residuals=False, difference=False):
        """xb (default), residuals, optionally first-differenced."""
        _data = self._data if data is None else data
        _pn = mhb_Panel(_data, self.ivar, self.tvar, self._delta)
        _fit = np.zeros((_pn.N, _pn.T))
        for _spec in self._xspecs:
            _fit = _fit + self.params[_spec[0]] * _pn.var(_spec)
        _fit = _fit + self.params.get("_cons", 0.0)
        if residuals:
            _fit = _pn.var(self._depspec) - _fit
        if difference:
            _fit = _fit - mhb_shift(_fit, 1)
        _out = np.full(len(_data), np.nan)
        _out[_pn.ok] = _fit[_pn.i, _pn.t]
        return pd.Series(_out, index=_data.index, name="residuals" if residuals else "xb")

    # ----- text output
    def mhb_header(self):
        _bar = "=" * 78
        _title = (f"Dynamic panel-data estimation, {'two' if self.twostep else 'one'}-step "
                  f"{self.esttype} GMM")

        def mhb_pair(_l, _lv, _r, _rv):
            return f"{_l:<16}{str(_lv):>20}   {_r:<22}{str(_rv):>17}"

        _dm, _dr = ["." if _v is None else _v for _v in (self.df_m, self.df_r)]
        _stat = ((f"F({_dm}, {_dr}):", self.F, "Prob > F:", self.F_p) if self.small
                 else (f"Wald chi2({_dm}):", self.chi2, "Prob > chi2:", self.chi2p))
        mhb_fmt = lambda _v, _f: "." if _v is None else format(_v, _f)
        _lines = [_title.center(78), _bar,
                  mhb_pair("Dep. Variable:", self.depvar[:20], "Number of obs:", self.N),
                  mhb_pair("Group variable:", self.ivar[:20], "Number of groups:", self.N_g),
                  mhb_pair("Time variable:", self.tvar[:20], "Obs per group: min:", self.g_min),
                  mhb_pair("No. Instruments:", self.j, "avg:", f"{self.g_avg:.2f}"),
                  mhb_pair(_stat[0], mhb_fmt(_stat[1], ".2f"), "max:", self.g_max),
                  mhb_pair(_stat[2], mhb_fmt(_stat[3], ".3f"), "", "")]
        if self.clustvars:
            _on = ("for multiway clustering" if len(self.clustvars) > 1
                   else f"for clustering on {self.clustvars[0]}")
            _lines.append(f"(Std. err. adjusted {_on})".rjust(78))
        return _lines

    def mhb_table(self):
        _stat = "t" if self.small else "z"
        _q = (100 - self.level) / 200
        _ci = self.conf_int()
        _vt = {True: "Corrected" if self.twostep else "Robust", False: ""}[self.robust]
        _lines = ["=" * 78]
        if _vt:
            _lines.append(f"{'':<16}{'':>10}{_vt:>11}")
        _lines += [f"{'':<16}{'coef':>10}{'std err':>11}{_stat:>9}{'P>|' + _stat + '|':>9}"
                   f"{f'[{_q:.3f}':>11}{f'{1 - _q:.3f}]':>12}", "-" * 78]
        for _n in self.params.index:
            _name = _n if len(_n) <= 16 else _n[:7] + "~" + _n[-8:]
            if self.params[_n] == 0 and self.bse[_n] == 0:
                _lines.append(f"{_name:<16}{0:>10}  (omitted)")
                continue
            _lines.append(f"{_name:<16}{self.params[_n]:>10.4g}{self.bse[_n]:>11.4g}"
                          f"{self.tvalues[_n]:>9.2f}{self.pvalues[_n]:>9.3f}"
                          f"{_ci.lower[_n]:>11.4g}{_ci.upper[_n]:>12.4g}")
        _lines.append("=" * 78)
        if self.twostep and not self.robust:
            _lines += ["Warning: Uncorrected two-step standard errors are unreliable.", ""]
        return _lines

    def mhb_instruments(self):
        _out = []
        _eqname = self.transform
        for _eq in range(2 if self.esttype == "system" else 1):
            _head = False
            for _kind, _infos in (("iv", self.ivinfo), ("gmm", self.gmminfo)):
                _sub = False
                for _g in _infos:
                    if _g["eq"] == _eq:
                        continue
                    if not _head:
                        _out.append(f"Instruments for {_eqname} equation")
                        _head = True
                    if not _sub:
                        _out.append("  Standard" if _kind == "iv" else
                                    "  GMM-type (missing=0, separate instruments for each "
                                    "period unless collapsed)")
                        _sub = True
                    _v = _g["vars"]
                    _many = len(_v.split()) > 1
                    _grp = f"({_v})" if _many else _v
                    if _kind == "iv":
                        if _eq or _g["passthru"]:
                            _line = _v
                        else:
                            _line = ("FO" if _eqname == "orthogonal deviations" else "") + "D." + _grp
                        if _g["mz"]:
                            _line += ", missing recoded as zero"
                    else:
                        _shift = int(bool(_eq) and bool(_g["eq"]))
                        _a, _b = (_x - _shift for _x in _g["lags"])
                        mhb_lagtxt = lambda _x: "." if np.isinf(_x) else str(int(_x))
                        if _b > _a and not (_eq and _g["eq"]):
                            _lag = f"L({mhb_lagtxt(_a)}/{mhb_lagtxt(_b)})"
                        elif _a:
                            _lag = f"L{int(_a)}" if _a > 1 else "L"
                        else:
                            _lag = ""
                        _line = (("BOD." if not _eq and _g["orthogonal"] else "")
                                 + ("D" if _eq and not _g["passthru"] else "")
                                 + _lag + "." + _grp + (" collapsed" if _g["collapse"] else ""))
                    _out += mhb_wrap(_line)
            _eqname = "levels"
        return _out

    def mhb_footer(self):
        _rule = "-" * 78
        _out = self.mhb_instruments() + [_rule]
        for _i, (_zv, _pv) in enumerate(self.ar, 1):
            _left = f"Arellano-Bond test for AR({_i}) in {self.artype}:"
            _out.append(f"{_left:<51}z = {_zv:6.2f}  Pr > z = {_pv:6.3f}")

        def mhb_test(_left, _df, _val, _p):
            _s = f"{_left}chi2({_df})"
            return f"{_s:<48}={_val:7.2f}".ljust(58) + f"Prob > chi2 = {_p:6.3f}"

        _out += [_rule, mhb_test("Sargan test of overid. restrictions: ", self.sar_df,
                                 self.sargan, self.sarganp),
                 "  (Not robust, but not weakened by many instruments.)"]
        _rob = self.twostep or self.robust
        if _rob:
            _out += [mhb_test("Hansen test of overid. restrictions: ", self.hansen_df,
                              self.hansen, self.hansenp),
                     "  (Robust, but weakened by many instruments.)"]
        _name = "Hansen" if _rob else "Sargan"
        if len(self.diffsargan):
            _out += ["", f"Difference-in-{_name} tests of exogeneity of instrument subsets:"]
            for _r in self.diffsargan.itertuples():
                _out.append(f"  {_r.group}")
                for _left, _df, _val, _p in (
                        (f"    {_name} test excluding group:", _r.excl_df, _r.excl, _r.excl_p),
                        ("    Difference (null H = exogenous):", _r.diff_df, _r.diff, _r.diff_p)):
                    _val = 0.0 if abs(_val) < 0.005 else _val       # avoid "-0.00"
                    _s = f"{_left:<37}chi2({_df})"
                    _out.append(f"{_s:<48}={_val:7.2f}".ljust(58) + f"Prob > chi2 = {_p:6.3f}")
        if self.pca:
            _out += [_rule,
                     f"Extracted {self.pca['components']} principal components from GMM-style instruments",
                     f"  Portion of variance explained by the components = {self.pca['pcaR2']:6.3f}",
                     f"  Kaiser-Meyer-Olkin measure of sampling adequacy = {self.pca['kmo']:6.3f}"]
        return _out

    def summary(self):
        _pre = list(self.notes)
        if self.sum_weights is not None:
            _pre.append(f"(sum of weights is {self.sum_weights:g})")
        return "\n".join(_pre + self.mhb_header() + self.mhb_table() + self.mhb_footer())

    def __repr__(self):
        return self.summary()
