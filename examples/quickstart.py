"""Arellano-Bond employment data: system GMM with xtabond2."""
import pandas as pd

from xtabond2 import citation, gmm, iv, xtabond2

# downloaded from Stata Press; .dta keeps Stata's float storage type
data = pd.read_stata("https://www.stata-press.com/data/r19/abdata.dta")

# Stata: xtabond2 n L.n L(0/1).(w k) yr*, gmm(L.(n w k)) iv(yr*, eq(level)) h(2) robust twostep small
res = xtabond2(data, "n L.n L(0/1).(w k) yr*", ivar="id", tvar="year",
               gmmstyle=[gmm("L.(n w k)")], ivstyle=[iv("yr*", equation="level")],
               h=2, robust=True, twostep=True, small=True)
print(res.summary())
print(res.predict(residuals=True).describe())
print(citation())
