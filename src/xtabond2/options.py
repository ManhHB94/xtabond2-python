# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2003-2025 David Roodman (original Stata/Mata xtabond2)
# Copyright (C) 2026 Manh Hoang-Ba (Python port)
"""gmmstyle() and ivstyle() specifications."""
from dataclasses import dataclass


@dataclass
class gmm:
    """gmmstyle(varlist, laglimits() collapse orthogonal equation() passthru split)."""
    varlist: str
    laglimits: tuple = (1, None)
    collapse: bool = False
    orthogonal: bool = False
    equation: str = "both"
    passthru: bool = False
    split: bool = False


@dataclass
class iv:
    """ivstyle(varlist, equation() passthru mz)."""
    varlist: str
    equation: str = "both"
    passthru: bool = False
    mz: bool = False
