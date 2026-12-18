"""Extract one whole molecule of the benzene-bridged bis(oxoverdazyl)s from their COD CIFs.

    .venv/bin/python scripts/extract_bisverdazyl.py

COD 4023007 (para, 1,4-) and 4023008 (meta, 1,3-), Gilroy et al., J. Org. Chem. 72, 8062 (2007), 193 K.
para: the molecule sits on an inversion centre (C2/c, Z = 4), so it is built as the asymmetric
unit plus its image through (1/2, 0, 0); ASE's expansion of this setting gives a wrong benzene bond.
meta: symmetry expansion with ASE, one connected 64-atom cluster from a 3x3x3 supercell.
Checks: verdazyl-benzene twists 27.5 (para) and 15.3/6.0 (meta) as published.  X-H bonds stretched to neutron-like lengths (C-H 1.09 A) along the X-ray bond direction.
"""
from pathlib import Path
import numpy as np
from ase.io import read
from ase.neighborlist import natural_cutoffs, NeighborList
from scipy.sparse.csgraph import connected_components

ROOT = Path(__file__).resolve().parents[1]
CIF = ROOT / "results/bisverdazyl/cif"
def para_by_inversion(path):
    import re
    txt = path.read_text()
    a, b, c, beta = 26.760, 5.9051, 16.435, np.radians(112.993)
    M = np.array([[a, 0, 0], [0, b, 0], [c * np.cos(beta), 0, c * np.sin(beta)]])
    rows = re.findall(r"^(\w+)\s+([A-Z][a-z]?)\s+(-?[\d.]+)(?:\(\d+\))?\s+(-?[\d.]+)(?:\(\d+\))?\s+"
                      r"(-?[\d.]+)(?:\(\d+\))?\s+[\d.]+(?:\(\d+\))?\s+U", txt, re.M)
    S = [r[1] for r in rows]
    F = np.array([[float(x) for x in r[2:5]] for r in rows])
    assert len(S) == 32
    return S * 2, np.vstack([F, 2 * np.array([0.5, 0.0, 0.0]) - F]) @ M


for cod, name in (("4023007", "para"), ("4023008", "meta")):
    if name == "para":
        from ase import Atoms
        S0, X0 = para_by_inversion(CIF / f"{cod}.cif")
        m = Atoms(S0, positions=X0)
        X = m.positions.copy(); S = m.get_chemical_symbols()
        whole = [0]
    else:
        cell = read(CIF / f"{cod}.cif")
        sc = cell.repeat((3, 3, 3))
        nl = NeighborList(natural_cutoffs(sc), self_interaction=False, bothways=True); nl.update(sc)
        n, lab = connected_components(nl.get_connectivity_matrix(sparse=True))
        centre = sc.get_cell().sum(0) / 2
        whole = [c for c in range(n) if (lab == c).sum() == 64]
        best = min(whole, key=lambda c: np.linalg.norm(sc.positions[lab == c].mean(0) - centre))
        m = sc[lab == best]
        X = m.positions.copy(); S = m.get_chemical_symbols()
    assert m.get_chemical_formula() == "C22H32N8O2", m.get_chemical_formula()
    for i, s in enumerate(S):
        if s == "H":
            d = np.linalg.norm(X - X[i], axis=1); d[i] = 9
            j = int(np.argmin(d)); assert S[j] == "C", S[j]
            v = X[i] - X[j]; X[i] = X[j] + 1.09 * v / np.linalg.norm(v)
    X -= X.mean(0)
    out = ROOT / f"results/bisverdazyl/{name}_xray.xyz"
    out.write_text(f"{len(S)}\nCOD {cod} (193 K), one molecule, C-H normalised to 1.09 A\n"
                   + "\n".join(f"{s} {x:.5f} {y:.5f} {z:.5f}" for s, (x, y, z) in zip(S, X)) + "\n")
    print(name, out.name, len(whole), "whole molecules in supercell")
