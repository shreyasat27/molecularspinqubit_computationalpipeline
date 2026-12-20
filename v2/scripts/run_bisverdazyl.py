"""Benchmark (weak coupling): BS-DFT J of the benzene-bridged bis(1,5-diisopropyl-6-oxoverdazyl)s.

    OMP_NUM_THREADS=4 .venv/bin/python scripts/run_bisverdazyl.py para|meta [XC]

Experiment: Gilroy et al., J. Org. Chem. 72, 8062 (2007), doi 10.1021/jo7014449; values from
Gilroy's PhD thesis (U. Victoria 2008, ch. 4) and Bodzioch et al., J. Org. Chem. 89, 6306 (2024).
Printed with H = -J S1.S2; converted here to H = -2J S1.S2:
  para (1,4-): J = -14.9 cm-1 (SQUID, crystal) and -15.0(7) cm-1 (half-field EPR, frozen toluene)
  meta (1,3-): J = +9.65(85) cm-1 (SQUID, 10 wt% in PVC; mean-field zJ' = -1.0 cm-1 in their fit)
Geometry: X-ray (COD 4023007 / 4023008, 193 K), C-H normalised to 1.09 A; no optimisation.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

from msq.dft.bs_dft import run_bs

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/bisverdazyl"
EXPT = {"para": -14.9, "meta": 9.65}


def main(name, xc="B3LYP", grid_level=3):
    log_f = OUT / f"run_{name}.log"

    def log(msg):
        line = f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {msg}"
        print(line, flush=True); log_f.open("a").write(line + "\n")

    lines = (OUT / f"{name}_xray.xyz").read_text().splitlines()[2:]
    S = [l.split()[0] for l in lines]
    X = np.array([[float(v) for v in l.split()[1:]] for l in lines])
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    np.fill_diagonal(D, 9)
    # the two verdazyl rings: N atoms + carbonyl O, split by the side of the molecule's long axis
    no = [i for i, s in enumerate(S) if s in "NO"]
    c = X[no].mean(0); u = np.linalg.svd(X[no] - c)[2][0]
    sites = {"ringA": [i for i in no if (X[i] - c) @ u < 0], "ringB": [i for i in no if (X[i] - c) @ u > 0]}
    assert len(sites["ringA"]) == len(sites["ringB"]) == 5, sites
    f = OUT / f"J_{name}_{xc}.json"
    if f.exists():
        log(f"{f.name} exists"); return
    atom = "; ".join(f"{s} {x:.6f} {y:.6f} {z:.6f}" for s, (x, y, z) in zip(S, X))
    r = run_bs(atom, xc, system=f"bisverdazyl {name}", basis="6-31g(d,p)", cart=True, density_fit=True,
               auxbasis="def2-universal-jkfit", sites=sites, max_memory=3000, stability=True, restart=True,
               grid_level=int(grid_level), chkfile=str(OUT / f"{name}_{xc}"), log=log)
    d = json.loads(r.to_json()); d.update(isomer=name, J_expt_cm=EXPT[name], geometry="X-ray")
    f.write_text(json.dumps(d, indent=2))
    log(f"{name} {xc}: J = {r.J_cm:.2f} cm-1 (expt {EXPT[name]})")


if __name__ == "__main__":
    main(*sys.argv[1:])
