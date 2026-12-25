"""Compare with Stata at Stata's printed precision."""
import warnings

import pytest
from reference import NL, T

from xtabond2 import xtabond2


def mhb_near(value, target, digits):
    return value == pytest.approx(target, abs=0.51 * 10 ** -digits + 2e-6 * abs(target))


def mhb_pairs(case, res):
    """Yield (label, python value, Stata value, decimals)."""
    keys = NL if len(case["b"] or case["se"] or []) == 5 else ["L.n", "w", "k"]
    for label, values, source in (("b", case["b"], res.params), ("se", case["se"], res.bse)):
        for key, target in zip(keys, values or []):
            yield f"{label}[{key}]", source[key], target, 6
    if case["cons"]:
        yield "cons", res.params["_cons"], case["cons"][0], 6
        yield "se_cons", res.bse["_cons"], case["cons"][1], 6
    for label, value, target in (("j", res.j, case["j"]), ("sargan", res.sargan, case["sar"]),
                                 ("hansen", res.hansen, case["han"])):
        if target is not None:
            yield label, value, target, 0 if label == "j" else 2
    for i, target in enumerate(case["ar"] or []):
        yield f"ar{i + 1}", res.ar[i][0], target, 2


@pytest.mark.parametrize("name", list(T))
def test_against_stata(name, abdata):
    case = T[name]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        res = xtabond2(abdata, case["spec"], ivar="id", tvar="year", **case["kw"])
    bad = [f"{lab}: {val} != {ref}" for lab, val, ref, dig in mhb_pairs(case, res)
           if val is None or not mhb_near(val, ref, dig)]
    if case["stat"] is not None:
        value = res.F if case["kw"].get("small") else res.chi2
        ok = (value == pytest.approx(case["stat"], rel=0.005) if case["stat"] > 1e6
              else mhb_near(value, case["stat"], 2))
        if not ok:
            bad.append(f"stat: {value} != {case['stat']}")
    if case["diff"] is not None:
        got = [(r.excl_df, r.excl, r.diff_df, r.diff) for r in res.diffsargan.itertuples()]
        assert len(got) == len(case["diff"])
        for row, ref in zip(got, case["diff"]):
            for val, target, dig in zip(row, ref, (0, 2, 0, 2)):
                if not mhb_near(val, target, dig):
                    bad.append(f"diff test: {val} != {target}")
    assert not bad, "; ".join(bad)
