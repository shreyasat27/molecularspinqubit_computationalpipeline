"""Import PyCCE 1.1.1 under current SciPy / pandas without editing site-packages.

PyCCE 1.1.1 does `from scipy.sparse.sputils import isintlike` (module removed in
SciPy >= 1.14) and calls `pandas.read_csv(..., delim_whitespace=True)` at import
time (keyword removed in pandas 3), and uses `np.unicode_` / `np.trapz`
(removed in NumPy 2).  We install a stand-in module, a thin read_csv wrapper and
the two NumPy aliases (only if missing), then import pycce.  Checked against
pycce 1.1.1 and upstream master d74d3cb (Jul 2026), which has the same issues.
"""
from __future__ import annotations

import sys
import types


def import_pycce():
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    for old, new in (("unicode_", "str_"), ("trapz", "trapezoid")):
        if old not in np.__dict__:
            setattr(np, old, getattr(np, new))

    try:
        from scipy.sparse import sputils  # noqa: F401
        has = hasattr(sputils, "isintlike")
    except ImportError:
        has = False
    if not has:
        from scipy.sparse import _sputils
        mod = types.ModuleType("scipy.sparse.sputils")
        mod.isintlike = _sputils.isintlike
        sys.modules["scipy.sparse.sputils"] = mod
        sp.sputils = mod

    if not getattr(pd.read_csv, "_msq_wrapped", False):
        _orig = pd.read_csv

        def read_csv(*args, delim_whitespace=None, **kw):
            if delim_whitespace:
                kw.setdefault("sep", r"\s+")
            return _orig(*args, **kw)

        read_csv._msq_wrapped = True
        pd.read_csv = read_csv

    import pycce
    return pycce
