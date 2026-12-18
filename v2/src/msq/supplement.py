"""Read geometries and J tables from the IJQC 2015 supporting information (.doc).

Source: D. Bhattacharya, S. Shil, A. Misra, L. Bytautas, D. J. Klein,
Int. J. Quantum Chem. 115, 1561 (2015), doi:10.1002/qua.24981, SI file
qua24981-sup-0001-suppinfo.doc.

The .doc is a legacy Word binary.  Geometry blocks are stored as 8-bit text,
Tables S1-S7 as UTF-16LE runs.  We extract printable runs of both kinds.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

_ATOM = re.compile(r"^\s*([A-Z][a-z]?)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$")
_LEVEL = re.compile(r"at\s+(U?[A-Za-z0-9\-]+)/6-31G\(d,p\) level|with\s+(U[A-Za-z0-9]+)/6-31G\(d,p\) level")
_NAME = re.compile(r"^\s*Diradical\s+(\d)\s*\(?([ct])\)?\s*$")


@dataclass
class Geometry:
    label: str          # e.g. "1(c)"
    level: str          # e.g. "UM06-2X" (optimisation level stated in the SI)
    symbols: list[str]
    coords: np.ndarray  # Angstrom, shape (n, 3)
    note: str = ""

    @property
    def formula(self) -> str:
        from collections import Counter
        c = Counter(self.symbols)
        return "".join(f"{e}{c[e]}" for e in sorted(c, key=lambda e: (e != "C", e != "H", e)))

    def xyz(self) -> str:
        lines = [str(len(self.symbols)),
                 f"diradical {self.label}, {self.level}/6-31G(d,p) geometry, IJQC 115, 1561 (2015) SI"]
        lines += [f"{s:2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, (x, y, z) in zip(self.symbols, self.coords)]
        return "\n".join(lines) + "\n"

    def pyscf_atom(self) -> str:
        return "; ".join(f"{s} {x:.8f} {y:.8f} {z:.8f}" for s, (x, y, z) in zip(self.symbols, self.coords))


def ascii_runs(data: bytes, minlen: int = 3) -> list[str]:
    return [m.group().decode("latin-1") for m in re.finditer(rb"[\x20-\x7e\t]{%d,}" % minlen, data)]


def utf16_runs(data: bytes, minlen: int = 2) -> list[str]:
    return [m.group().decode("utf-16le").strip()
            for m in re.finditer(rb"(?:[\x20-\x7e]\x00){%d,}" % minlen, data)]


def read_geometries(doc_path: str | Path) -> list[Geometry]:
    lines = ascii_runs(Path(doc_path).read_bytes())
    out: list[Geometry] = []
    level = None
    cur = None
    for ln in lines:
        m = _LEVEL.search(ln)
        if m:
            level = (m.group(1) or m.group(2))
            continue
        m = _NAME.match(ln)
        if m and level:
            if cur and cur.symbols:
                out.append(cur)
            cur = Geometry(f"{m.group(1)}({m.group(2)})", level, [], np.empty((0, 3)))
            continue
        m = _ATOM.match(ln)
        if m and cur is not None:
            cur.symbols.append(m.group(1))
            cur.coords = np.vstack([cur.coords, [float(m.group(k)) for k in (2, 3, 4)]])
            continue
        if cur is not None and cur.symbols and ln.strip().startswith("Table"):
            out.append(cur)
            cur = None
            level = None
    if cur and cur.symbols:
        out.append(cur)
    return out


def get_geometry(doc_path, label: str = "1(c)", level: str = "UM06-2X") -> Geometry:
    for g in read_geometries(doc_path):
        if g.label == label and g.level.upper() == level.upper():
            return g
    raise KeyError(f"{label} at {level} not found")


def no_spin_centres(geom: Geometry, max_bond: float = 1.35) -> list[tuple[int, int]]:
    """Indices (N, O) of N-O bonds (nitroxide/imino-nitroxide radical centres)."""
    pairs = []
    for i, si in enumerate(geom.symbols):
        if si != "O":
            continue
        for j, sj in enumerate(geom.symbols):
            if sj == "N" and np.linalg.norm(geom.coords[i] - geom.coords[j]) < max_bond:
                pairs.append((j, i))
    return pairs
