# xtabond2-python

`xtabond2` is a Python port of David Roodman's Stata command
[`xtabond2`](http://davidroodman.com): difference and system GMM estimators for
dynamic "small T, large N" panels (Arellano-Bond, Arellano-Bover/Blundell-Bond).

This is an independent reimplementation. It is not an official Stata product and
is not maintained or endorsed by David Roodman. Please report problems with the
Python code here, not to him.

## Citation

If you use this package, please cite, as the `xtabond2` help file asks:

> Roodman, D. 2009. How to do xtabond2: An introduction to difference and system
> GMM in Stata. *Stata Journal* 9(1): 86-136.

```python
from xtabond2 import citation
print(citation(bibtex=True))
```

## Installation

```bash
pip install git+https://github.com/ManhHB94/xtabond2-python.git
```

Requires Python 3.10+, NumPy, pandas and SciPy.

## Quick start

```python
import pandas as pd
from xtabond2 import xtabond2, gmm, iv
import requests
import pandas as pd

url = "https://www.stata-press.com/data/r19/abdata.dta"
file_path = "abdata.dta"

# Download the Stata dataset
response = requests.get(url, timeout=60)
response.raise_for_status()

with open(file_path, "wb") as f:
    f.write(response.content)

# Read the Stata dataset
data = pd.read_stata(file_path)

#data = pd.read_stata("https://www.stata-press.com/data/r19/abdata.dta")

res = xtabond2(data, "n L.n L(0/1).(w k) yr*", ivar="id", tvar="year",
               gmmstyle=[gmm("L.(n w k)")], ivstyle=[iv("yr*", equation="level")],
               h=2, robust=True, twostep=True, small=True)
print(res.summary())
```

The second argument lists the dependent variable first, then all regressors.

## Stata to Python

| Stata | Python |
|---|---|
| `xtset id year` | `ivar="id", tvar="year"` |
| `gmm(w, lag(2 4) collapse)` | `gmm("w", laglimits=(2, 4), collapse=True)` |
| `gmm(w, lag(2 .) eq(diff))` | `gmm("w", laglimits=(2, None), equation="diff")` |
| `gmm(w, orthogonal split passthru)` | `gmm("w", orthogonal=True, split=True, passthru=True)` |
| `iv(x, eq(level) mz passthru)` | `iv("x", equation="level", mz=True, passthru=True)` |
| `twostep robust small` | `twostep=True, robust=True, small=True` |
| `noleveleq noconstant orthogonal` | `noleveleq=True, noconstant=True, orthogonal=True` |
| `h(2) artests(3) arlevels` | `h=2, artests=3, arlevels=True` |
| `cluster(id year)` | `cluster="id year"` |
| `pca components(5)` | `pca=True, components=5` |
| `nodiffsargan level(90)` | `nodiffsargan=True, level=90` |
| `[aw=v]`, `[pw=v]`, `[fw=v]` | `weights="v", wtype="aweight"` (or `"pweight"`, `"fweight"`) |
| `if year > 1978` | `subset=data.year > 1978` |
| `predict r, residuals` | `res.predict(residuals=True)` |
| `predict d, difference` | `res.predict(difference=True)` |

Varlists accept `L.`, `D.`, `F.`, `L(0/2).(w k)`, `yr*`, `yr1980-yr1984`,
`i.year` and two-way continuous interactions (`c.w#c.k`, `c.w##c.k`).

Results are available as attributes: `params`, `bse`, `pvalues`, `conf_int()`,
`N`, `j`, `sargan`, `hansen`, `ar`, `diffsargan`, and the matrices `X`, `Y`,
`Z`, `H`, `A1`, `A2`.

## Validation

The port follows the Mata source of `xtabond2` 3.7.2. Coefficients, standard
errors and test statistics were compared with Stata output from `xtabond2` 3.7.0
on the Arellano-Bond employment data. Values printed in Roodman (2009) come from
an older release and differ in some statistics.

```bash
pip install -e ".[test]"
pytest
```

The reference tests download `abdata.dta` from Stata Press, or read the file
named in `XTABOND2_ABDATA`. They are skipped if the data cannot be read.

## Differences from Stata

- `nomata`, `by:` and the variable-creating side of `svmat`/`svvar` are not ported.
- When regressors are exactly collinear (for example `yr*` plus a constant), the
  omitted dummy depends on floating-point rounding and may differ from Stata or
  between platforms. The fit is the same; the constant and dummy coefficients
  shift with the base year. Drop one dummy yourself for identical output.
- Stata stores most variables as `float`. Read `.dta` files with
  `pandas.read_stata` to start from the same numbers.
- Some Stata behaviour is reproduced on purpose: with weights the Wald/F degrees
  of freedom can be missing, and with `pca` the "Obs per group" minimum and
  maximum show the number of instrument columns.
- With few clusters relative to instruments, results can match Stata and still be
  meaningless (omitted coefficients, Hansen statistic of 0).

## License

GPL-3.0-or-later, the same license as `xtabond2`. See [LICENSE](LICENSE).

Original Stata/Mata code: Copyright (C) 2003-2025 David Roodman.
Python port: Copyright (C) 2026 Manh Hoang-Ba.

This program is distributed without any warranty.
