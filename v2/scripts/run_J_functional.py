"""J of the three verdazyl benchmarks with a second functional (default M06-2X, 54 % exact exchange).

    OMP_NUM_THREADS=4 .venv/bin/python scripts/run_J_functional.py [XC] [GRID]

Same protocol as the B3LYP benchmarks (6-31G(d,p) cart, DF def2-universal-jkfit, Yamaguchi,
stability following, same geometries), with a finer grid (level 4) because Minnesota
functionals are grid-sensitive. Order: biverdazyl (planar, 30 atoms), para, meta (64 atoms).
Results: results/biverdazyl/J_twist0_<XC>.json, results/bisverdazyl/J_<isomer>_<XC>.json.
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import run_biverdazyl as rb          # noqa: E402
import run_bisverdazyl as rbis       # noqa: E402
from msq.dft.bs_dft import run_bs    # noqa: E402


def biverdazyl(xc, grid):
    f = rb.OUT / f"J_twist0_{xc}.json"
    if f.exists():
        rb.log(f"{f.name} exists"); return
    sym, _, quad, m = rb.start_geometry()
    side = rb.side_of(m, quad[1], quad[2])
    lines = (rb.OUT / "opt_triplet_B3LYP.xyz").read_text().splitlines()[2:]
    assert [l.split()[0] for l in lines] == sym
    xyz = np.array([[float(v) for v in l.split()[1:]] for l in lines])
    rings = {"ringA": [i for i in range(len(sym)) if i not in side and sym[i] in "NO"],
             "ringB": [i for i in side if sym[i] in "NO"]}
    r = run_bs(rb.atom_str(sym, xyz), xc, system=f"biverdazyl twist 0 {xc}", basis="6-31g(d,p)", cart=True,
               density_fit=True, auxbasis="def2-universal-jkfit", sites=rings, max_memory=3000, stability=True, restart=True,
               grid_level=grid, chkfile=str(rb.OUT / f"twist0_{xc}"), log=rb.log)
    d = json.loads(r.to_json()); d.update(twist_deg=0, J_expt_cm=-380.0, geometry="UB3LYP triplet, planar")
    f.write_text(json.dumps(d, indent=2))
    rb.log(f"biverdazyl {xc}: J = {r.J_cm:.1f} cm-1 (expt -380)")


if __name__ == "__main__":
    xc = sys.argv[1] if len(sys.argv) > 1 else "M06-2X"
    grid = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    biverdazyl(xc, grid)
    for iso in ("para", "meta"):
        rbis.main(iso, xc, grid)
