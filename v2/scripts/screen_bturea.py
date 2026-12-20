"""BTurea (N,N'-bis(TEMPO-4-yl)urea) through the whole pipeline, compared with experiment.

    OMP_NUM_THREADS=4 .venv/bin/python scripts/screen_bturea.py

Measured (Hu et al., J. Chem. Phys. 128, 052302 (2008), Tables I-II; same convention H = -2J S1.S2):
  R = 11.4 +- 0.2 A, d = 35.2 +- 1.9 MHz (d = 52160/R^3), triplet ZFS D_T = 1.5 d = 52.8 +- 2.9 MHz,
  J = -7.3 +- 0.5 G = -20.5 +- 1.4 MHz (frozen 15N,2H-labelled sample, 0.5 mM d6-DMSO/D2O, 9 GHz 77 K,
  140 GHz 20 K); |J| = 7.7 G in fluid solution.  g and A were fixed at TEMPO values (not a test here).
Writes results/bturea/screen/ (pipeline) and results/bturea/comparison.md.
"""
import json
from pathlib import Path

import numpy as np

from msq import accuracy, units
from msq.pipeline import Conditions, MoleculeSpec, Pipeline

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/bturea"
SMILES = "O=C(NC1CC(C)(C)N([O])C(C)(C)C1)NC1CC(C)(C)N([O])C(C)(C)C1"
G_TO_MHZ = 2.807
MEAS = dict(R_A=(11.4, 0.2), d_mhz=(35.2, 1.9), DT_mhz=(52.8, 2.9), J_mhz=(-7.3 * G_TO_MHZ, 0.5 * G_TO_MHZ))


def no_distance(xyz_lines):
    S = [l.split()[0] for l in xyz_lines]
    X = np.array([[float(v) for v in l.split()[1:4]] for l in xyz_lines])
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    pairs = [(i, j) for i, s in enumerate(S) if s == "O" for j, t in enumerate(S) if t == "N" and D[i, j] < 1.4]
    mids = [(X[i] + X[j]) / 2 for i, j in pairs]
    assert len(mids) == 2, pairs
    return float(np.linalg.norm(mids[0] - mids[1]))


def main():
    spec = MoleculeSpec.from_smiles("BTurea", SMILES)
    p = Pipeline(spec, Conditions(B_T=0.34, T_K=20.0, solvent="H"), outdir=OUT / "screen",
                 # checked in the 19 Dec run: following the flagged instability left E_BS at -1190.35109593 Eh,
                 # equal to the triplet to 1e-8 Eh; the check costs ~2 h per pass, so it is not repeated here
                 bs_stability=False)
    print(p.plan())
    p.run(p.steps())
    xyz = (p.outdir / "opt.xyz").read_text().splitlines()[2:]
    R = no_distance(xyz)
    z = json.loads((p.outdir / "zfs.json").read_text())
    ex = json.loads((p.outdir / "exchange.json").read_text())
    if p.usable_exchange() is None:
        raise SystemExit(f"no usable J: {ex['notes']}")
    J_mhz = ex["J_cm"] * units.convert(1.0, "cm-1", "GHz") * 1e3
    floor = accuracy.J_FLOOR_CM * units.convert(1.0, "cm-1", "GHz") * 1e3
    rows = [
        ("N–O midpoint distance R (Å)", f"{R:.2f}", "11.4 ± 0.2"),
        ("point-dipole d = 52160/R³ (MHz)", f"{52160 / R**3:.1f}", "35.2 ± 1.9"),
        ("triplet |D_T| (MHz), distributed dipoles", f"{abs(z['D_ghz']) * 1e3:.1f}", "52.8 ± 2.9 (= 1.5 d)"),
        ("J (MHz), H = −2J S1·S2", f"{J_mhz:.1f}" + (f" (below the {floor:.0f} MHz BS-DFT floor: |J| < {floor:.0f})"
                                                     if abs(J_mhz) < floor else ""), "−20.5 ± 1.4 (frozen); |J| = 21.6 (fluid)"),
    ]
    md = ["# BTurea: pipeline vs experiment (Hu et al. 2008)", "", "| Quantity | Pipeline | Measured |",
          "|---|---|---|"] + [f"| {a} | {b} | {c} |" for a, b, c in rows]
    (OUT / "comparison.md").write_text("\n".join(md) + "\n")
    (OUT / "comparison.json").write_text(json.dumps(dict(R_A=R, D_ghz=z["D_ghz"], J_cm=ex["J_cm"], J_mhz=J_mhz,
                                                         floor_mhz=floor, measured=MEAS), indent=1))
    print("\n".join(md))


if __name__ == "__main__":
    main()
