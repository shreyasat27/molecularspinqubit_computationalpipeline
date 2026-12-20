"""CASSCF/NEVPT2 J of the verdazyl benchmarks.

    python scripts/run_multiref_J.py biverdazyl 2,2 auto

`auto`: all ring pi orbitals -> CASCI(14,10) -> keep those with occupation 0.02-1.98 -> CASSCF + NEVPT2.

Writes results/multiref/<molecule>.json after every active space.
"""
import json
import resource
import signal
import sys
import time
from pathlib import Path

import numpy as np

from msq.dft import multiref as mr

ROOT = Path(__file__).resolve().parents[1]
MOLECULES = {  # geometry, measured J (cm-1, H = -2J S1.S2), source
    "biverdazyl": ("results/biverdazyl/opt_triplet_B3LYP.xyz", -380.0, "Brook et al. 1996"),
    "para": ("results/bisverdazyl/para_xray.xyz", -14.9, "Gilroy et al. 2007"),
    "meta": ("results/bisverdazyl/meta_xray.xyz", 9.65, "Gilroy et al. 2007"),
    "1c": ("results/multiref/1c_UM06.xyz", None, "no measurement; B3LYP +9.47 at this geometry"),
}
FULL_PI = {"1c": "10,8"}       # all pi orbitals of both radicals; 14,10 for the verdazyls
SPACES = {"10,8": (4, 2), "2,2": (0, 0), "6,6": (2, 2), "14,10": (6, 2)}     # doubly occupied, empty pi orbitals


def verdazyl_sites(sym, xyz):
    """The five conjugated ring atoms N-N-C-N-N of each verdazyl ring."""
    xyz = np.asarray(xyz, float)
    bonded = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1) < 1.65
    heavy = [[j for j in np.flatnonzero(bonded[i]) if j != i and sym[j] != "H"] for i in range(len(sym))]
    sites = {}
    for c in (i for i, s in enumerate(sym) if s == "C"):
        inner = [j for j in heavy[c] if sym[j] == "N" and sum(sym[k] == "N" for k in heavy[j]) == 1]
        if len(inner) == 2 and not any(sym[k] == "O" for k in heavy[c]):
            outer = [next(k for k in heavy[j] if sym[k] == "N") for j in inner]
            sites[f"ring{len(sites) + 1}"] = [int(i) for i in (outer[0], inner[0], c, inner[1], outer[1])]
    assert len(sites) == 2, sites
    return sites


def imino_nitroxide_sites(sym, xyz):
    """O-N-C=N of each imino nitroxide: 5 pi electrons in 4 orbitals per radical."""
    xyz = np.asarray(xyz, float)
    bonded = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1) < 1.65
    near = lambda i, el: [int(j) for j in np.flatnonzero(bonded[i]) if j != i and sym[j] == el]
    sites = {}
    for o in (i for i, s in enumerate(sym) if s == "O"):
        for n in near(o, "N"):
            c = next(c for c in near(n, "C") if len(near(c, "N")) == 2)
            sites[f"NO{len(sites) + 1}"] = [o, n, c, next(k for k in near(c, "N") if k != n)]
    assert len(sites) == 2, sites
    return sites


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, lambda *_: sys.exit("stopped"))      # clean exit removes the large temp file
    name, spaces = sys.argv[1], sys.argv[2:] or ["2,2"]
    path, exp, source = MOLECULES[name]
    rows = [l.split() for l in (ROOT / path).read_text().splitlines()[2:] if l.split()]
    sites = (imino_nitroxide_sites if name == "1c" else verdazyl_sites)([r[0] for r in rows], [r[1:4] for r in rows])
    out = ROOT / "results/multiref"
    out.mkdir(parents=True, exist_ok=True)
    f = out / f"{name}.json"
    res = json.loads(f.read_text()) if f.exists() else dict(
        molecule=name, geometry=path, basis="6-31G(d,p) cart", measured_J_cm=exp, source=source, sites=sites, runs={})
    log = lambda m: print(time.strftime("%H:%M:%S"), m, flush=True)
    t = time.time()
    mf = mr.triplet_reference("\n".join(" ".join(r[:4]) for r in rows), chk=str(out / f"{name}_rohf.chk"))
    log(f"{name}: ROHF E={mf.e_tot:.8f} conv={mf.converged} nbf={mf.mol.nao_nr()} naux={mf.with_df.get_naoaux()} {time.time() - t:.0f}s")
    for sp in spaces:
        key = sp
        if sp == "auto":
            full = FULL_PI.get(name, "14,10")
            mo, ncas, nel, _ = mr.active_space(mf, sites, *SPACES[full])
            mo, ncas, nel, occ = mr.reduce_active_space(mf, mo, ncas, nel)
            sp = f"{nel},{ncas}"
            key = f"auto_{sp}"
            SPACES[key] = (nel // 2 - 1, ncas - nel // 2 - 1)
            f_mo = out / f"{name}_{key.replace(',', '_')}.npy"
            if not f_mo.exists():
                np.save(f_mo, mo)
            log(f"auto: CASCI({full}) occupations {occ} -> CAS({sp})")
        elif sp.startswith("reduce:"):            # e.g. reduce:14,10 -> start a smaller space from its natural orbitals
            big = sp.split(":")[1]
            nel, ncas = map(int, big.split(","))
            mo, ncas, nel, occ = mr.reduce_active_space(mf, np.load(out / f"{name}_{big.replace(',', '_')}.npy"), ncas, nel)
            key = sp = f"{nel},{ncas}"
            SPACES[sp] = (nel // 2 - 1, ncas - nel // 2 - 1)
            np.save(out / f"{name}_{sp.replace(',', '_')}.npy", mo)
            log(f"reduced CAS({big}) with occupations {occ} to CAS({sp})")
        r = mr.exchange(mf, sites, *SPACES[key], log=log, orbitals=str(out / f"{name}_{key.replace(',', '_')}.npy"))
        res["runs"][key] = r
        f.write_text(json.dumps(res, indent=1))
        log(f"{sp}: measured {exp}; pi weights {r['pi_weights']}; notes {r['notes']}; "
            f"peak memory {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9:.1f} GB")
