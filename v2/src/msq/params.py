"""Parameters with uncertainty and provenance.

Every number fed into the pipeline is a :class:`Parameter`.  A Parameter
without a source cannot be created: this is how v2 enforces "no placeholder
values".  ``kind`` records what sort of number it is:

* ``"literature"`` - taken from a paper (source = citation + table/page)
* ``"computed"``   - produced by this pipeline (source = notebook / output file)
* ``"condition"``  - an operating condition chosen by us (field, temperature,
                     drive amplitude); the source states why it was chosen
* ``"threshold"``  - a criterion threshold; the source gives its justification
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Iterable

import numpy as np

from . import units

KINDS = ("literature", "computed", "condition", "threshold")


@dataclass(frozen=True)
class Parameter:
    name: str
    value: float
    unit: str
    source: str
    kind: str = "literature"
    unc: float = 0.0          # symmetric half-width of the stated interval
    lo: float | None = None   # optional explicit interval (overrides unc)
    hi: float | None = None
    note: str = ""

    def __post_init__(self):
        if not isinstance(self.source, str) or not self.source.strip():
            raise ValueError(f"Parameter {self.name!r} has no source; placeholders are not allowed")
        if self.kind not in KINDS:
            raise ValueError(f"kind must be one of {KINDS}, got {self.kind!r}")
        if self.unc < 0:
            raise ValueError("unc must be >= 0")
        lo, hi = self.interval
        if not lo <= self.value <= hi:
            raise ValueError(f"{self.name}: value {self.value} outside its interval [{lo}, {hi}]")

    @property
    def interval(self) -> tuple[float, float]:
        lo = self.value - self.unc if self.lo is None else self.lo
        hi = self.value + self.unc if self.hi is None else self.hi
        return (lo, hi)

    def to(self, unit: str) -> "Parameter":
        """Same parameter in another energy unit (only for energy-like units)."""
        if unit == self.unit:
            return self
        f = units.convert(1.0, self.unit, unit)
        lo, hi = self.interval
        a, b = sorted((lo * f, hi * f))
        return replace(self, value=self.value * f, unit=unit, unc=0.0, lo=a, hi=b)

    def samples(self, n: int = 3) -> np.ndarray:
        """Evenly spaced values across the interval (always includes the ends)."""
        lo, hi = self.interval
        if lo == hi:
            return np.array([self.value])
        return np.unique(np.concatenate([np.linspace(lo, hi, n), [self.value]]))

    def __str__(self):
        lo, hi = self.interval
        rng = f" [{lo:.4g}, {hi:.4g}]" if lo != hi else ""
        src = self.source
        if src.lower().startswith(self.kind + ":"):
            src = src[len(self.kind) + 1:].strip()
        return f"{self.name} = {self.value:.4g}{rng} {self.unit}  ({self.kind}: {src})"


@dataclass
class ParameterSet:
    """A named collection of Parameters describing one molecule + conditions."""
    label: str
    params: dict[str, Parameter] = field(default_factory=dict)

    def add(self, p: Parameter) -> "ParameterSet":
        self.params[p.name] = p
        return self

    def __getitem__(self, k) -> Parameter:
        return self.params[k]

    def __contains__(self, k):
        return k in self.params

    def get(self, k, default=None):
        return self.params.get(k, default)

    def table(self) -> str:
        return "\n".join(str(p) for p in self.params.values())

    def corners(self, names: Iterable[str]) -> list[dict[str, float]]:
        """All combinations of interval ends (+ central value) for the named params.

        Used by the scorecard to propagate uncertainty by bounding, not by
        assuming a distribution.
        """
        names = [n for n in names if n in self.params]
        grids = [sorted({*self.params[n].interval, self.params[n].value}) for n in names]
        mesh = np.array(np.meshgrid(*grids, indexing="ij")).reshape(len(names), -1).T if names else np.empty((1, 0))
        return [dict(zip(names, row)) for row in mesh]
