"""Hyperfine tensors of 1(c) (triplet, S = 1) from the saved UB3LYP/6-31G(d,p) wavefunction.

    .venv/bin/python scripts/hyperfine_1c.py
Writes results/hyperfine_1c.json and prints a summary.
"""
import json
from pathlib import Path

import numpy as np
from pyscf import lib, scf

from msq.decoherence.hyperfine import molecule_hyperfine

ROOT = Path(__file__).resolve().parents[1]
CHK = ROOT / "results/bs_dft/1c_UM06_B3LYP.hs.chk"

mol = lib.chkfile.load_mol(str(CHK))
d = lib.chkfile.load(str(CHK), "scf")
dm = scf.uhf.make_rdm1(d["mo_coeff"], d["mo_occ"])
hf = molecule_hyperfine(mol, dm, S=1.0)
rows = [dict(index=h["index"], element=h["element"], isotope=h["isotope"], xyz=h["xyz"].tolist(),
             A_iso=h["A_iso"], A=h["A"].tolist(), spin_pop=h["spin_pop"],
             A_max_abs=float(np.max(np.abs(np.linalg.eigvalsh(h["A"]))))) for h in hf]
meta = dict(source="computed: UB3LYP(VWN3)/6-31G(d,p) cart, triplet, SI UM06 geometry of 1(c); "
                   "Fermi contact from AO spin density at nuclei; anisotropic part = distributed point "
                   "dipoles from Mulliken spin populations (on-site term omitted)", S=1)
(ROOT / "results/hyperfine_1c.json").write_text(json.dumps(dict(meta=meta, nuclei=rows), indent=1))
for el in ("N", "H", "C"):
    sub = sorted([r for r in rows if r["element"] == el], key=lambda r: -abs(r["A_iso"]))
    print(el, "largest |A_iso| (MHz):", [round(r["A_iso"], 2) for r in sub[:6]],
          " max |A| principal:", round(max(r["A_max_abs"] for r in sub), 2))
print("spin pops N,O:", [round(h["spin_pop"], 3) for h in hf if h["element"] == "N"])
