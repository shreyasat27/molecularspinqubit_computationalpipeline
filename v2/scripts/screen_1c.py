"""Run 1(c) through the screening driver, reusing the DFT already done.

    OMP_NUM_THREADS=1 .venv/bin/python scripts/screen_1c.py

Seeds results/screen/1c_UM06/ with the UB3LYP triplet (results/bs_dft/1c_UM06_B3LYP.*),
the B3LYP broken-symmetry J, the CASSCF/NEVPT2 J (results/multiref/1c.json), and the g tensor / hyperfine from scripts/gtensor.py 1c
(when present), then lets the driver compute D, T2 and the report.
"""
import json
import shutil
from pathlib import Path

import numpy as np
from pyscf import lib, scf

from msq.decoherence.hyperfine import mulliken_spins
from msq.pipeline import Conditions, MAGNETIC, MoleculeSpec, Pipeline
from msq.supplement import get_geometry, no_spin_centres

ROOT = Path(__file__).resolve().parents[1]
g = get_geometry(ROOT / "sources/papers/qua24981-sup-0001-suppinfo.doc", "1(c)", "UM06")
core = [list(p) for p in no_spin_centres(g)]
spec = MoleculeSpec.from_xyz("1c_UM06", g.xyz(), 3, core_sites=core,
                             geometry_source="IJQC 2015 SI, UM06/6-31G(d,p) geometry of 1(c)")
p = Pipeline(spec, Conditions(B_T=0.34, T_K=4.0, solvent="H"))
out = p.outdir
src = ROOT / "results/bs_dft"
if not (out / "hs.chk").exists():
    shutil.copy(src / "1c_UM06_B3LYP.hs.chk", out / "hs.chk")
if not (out / "scf.json").exists():
    mol = lib.chkfile.load_mol(str(out / "hs.chk")); d = lib.chkfile.load(str(out / "hs.chk"), "scf")
    s = mulliken_spins(mol, scf.uhf.make_rdm1(d["mo_coeff"], d["mo_occ"]))
    bs = json.loads((src / "1c_UM06_B3LYP.json").read_text())
    p._save("scf", dict(energy=float(d["e_tot"]), s2=bs["hs"]["s2"], converged=True, nbf=mol.nao_nr(),
                        spin_pop=s.tolist(), method="UKS B3LYP(VWN3)/6-31G(d,p) cart, DF (from results/bs_dft)",
                        geometry=spec.geometry_source))
if not (out / "exchange.json").exists():
    p._save("exchange", json.loads((src / "1c_UM06_B3LYP.json").read_text()))
mr = ROOT / "results/multiref/1c.json"          # CASSCF/NEVPT2 J (scripts/run_multiref_J.py 1c auto)
if mr.exists() and not (out / "exchange_nevpt2.json").exists():
    d = json.loads(mr.read_text())
    run = d["runs"]["auto_6,6"]
    run.update(sites=d["sites"], geometry=d["geometry"], source="results/multiref/1c.json")
    p._save("exchange_nevpt2", run)
gj = ROOT / "results/gtensor/g_1c.json"
if gj.exists():
    d = json.loads(gj.read_text())
    if "g" in d and not (out / "g.json").exists():
        p._save("g", d["g"])
    if not (out / "hyperfine.json").exists():
        rows = d["hyperfine"]
        for r in rows:
            r["isotope"] = MAGNETIC.get(r["element"])
            r["A_max_abs"] = float(np.max(np.abs(r["principal"])))
        p._save("hyperfine", dict(nuclei=rows, method="Fermi contact + spin dipolar, UKS B3LYP"))
print(p.plan())
steps = ["zfs", "t2", "t2_variants", "eseem"] + (["g"] if (out / "g.json").exists() else []) + ["score"]
print(p.run([s for s in steps if s != "g"]))
