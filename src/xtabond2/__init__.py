# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2003-2025 David Roodman (original Stata/Mata xtabond2)
# Copyright (C) 2026 Manh Hoang-Ba (Python port)
"""xtabond2: difference and system GMM, a Python port of Stata's xtabond2.

If you use this package, please cite:
Roodman, D. 2009. How to do xtabond2: An introduction to difference and system
GMM in Stata. Stata Journal 9(1): 86-136.
"""
from .estimator import xtabond2
from .options import gmm, iv
from .results import XTAbond2Results

__version__ = "0.1.0"
__all__ = ["xtabond2", "gmm", "iv", "XTAbond2Results", "citation", "__version__"]

_APA = ("Roodman, D. (2009). How to do xtabond2: An introduction to difference and "
        "system GMM in Stata. The Stata Journal, 9(1), 86-136.")

_BIBTEX = """@article{roodman2009xtabond2,
  author  = {Roodman, David},
  title   = {How to do xtabond2: An introduction to difference and system {GMM} in {Stata}},
  journal = {The Stata Journal},
  year    = {2009},
  volume  = {9},
  number  = {1},
  pages   = {86--136}
}"""


def citation(bibtex=False):
    """Recommended citation from the xtabond2 help file."""
    return _BIBTEX if bibtex else _APA
