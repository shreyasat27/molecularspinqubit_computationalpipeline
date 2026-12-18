"""BS-DFT J for diradical 1(c) at SI geometries.  Long: run in the background.

    OMP_NUM_THREADS=1 .venv/bin/python scripts/run_bs_1c.py [job-id ...]

Each job writes results/bs_dft/<job>.json; finished jobs are skipped.
Job order: like-for-like replication first (M06 at the UM06 geometry vs SI
Table S4), then B3LYP and PBE0, then the geometry check at UPBEPBE.
"""
import json
import sys
import time
from pathlib import Path

import pyscf

from msq.dft.bs_dft import run_bs
from msq.supplement import get_geometry, no_spin_centres

ROOT = Path(__file__).resolve().parents[1]
SI = ROOT / "sources/papers/qua24981-sup-0001-suppinfo.doc"
OUT = ROOT / "results/bs_dft"
OUT.mkdir(parents=True, exist_ok=True)
LOG = OUT / "run.log"

JOBS = [  # (job id, SI geometry level, functional, grid level)
    ("1c_UM06_M06", "UM06", "M06", 4),
    ("1c_UM06_B3LYP", "UM06", "B3LYP", 3),
    ("1c_UM06_PBE0", "UM06", "PBE0", 3),
    ("1c_UPBEPBE_PBE0", "UPBEPBE", "PBE0", 3),
    ("1c_UPBEPBE_B3LYP", "UPBEPBE", "B3LYP", 3),
]


def log(msg):
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {msg}"
    print(line, flush=True)
    with LOG.open("a") as f:
        f.write(line + "\n")


def main(selected):
    log(f"start; pyscf {pyscf.__version__}; jobs {selected or 'all'}")
    for job, level, xc, grid in JOBS:
        if selected and job not in selected:
            continue
        out = OUT / f"{job}.json"
        if out.exists():
            log(f"{job}: done already, skipping")
            continue
        g = get_geometry(SI, "1(c)", level)
        (n1, o1), (n2, o2) = no_spin_centres(g)
        sites = {"NO_A": [n1, o1], "NO_B": [n2, o2]}
        t0 = time.time()
        r = run_bs(g.pyscf_atom(), xc, system=f"1(c)@{level}", basis="6-31g(d,p)", cart=True,
                   density_fit=True, auxbasis="def2-universal-jkfit", grid_level=grid,
                   sites=sites, max_memory=3000, chkfile=str(OUT / job), log=log, verbose=4)
        d = json.loads(r.to_json())
        d.update({"job": job, "geometry": f"IJQC 2015 SI, 1(c) {level}/6-31G(d,p)",
                  "pyscf": pyscf.__version__, "wall_seconds": time.time() - t0})
        out.write_text(json.dumps(d, indent=2))
        log(f"{job}: J = {r.J_cm:.3f} cm-1; site spins BS {r.bs.site_spins}; {time.time()-t0:.0f}s total")
    log("all requested jobs finished")


if __name__ == "__main__":
    main(sys.argv[1:])
