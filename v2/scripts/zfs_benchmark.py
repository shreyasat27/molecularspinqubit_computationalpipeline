"""Spin-spin D from the DFT spin density: biverdazyl benchmark and 1(c).

    OMP_NUM_THREADS=1 .venv/bin/python scripts/zfs_benchmark.py

Experiment (Brook et al., J. Phys. Chem. 100, 2066 (1996)), frozen CHCl3 (molecule
probably twisted in solution): |D| = 0.038 cm-1, E = 0.0016 cm-1.
Triplet UB3LYP/6-31G(d,p) at the planar optimised geometry and at 30 / 60 degree
twists; Mulliken spins -> distributed point dipoles between the two halves.
Writes results/zfs/zfs_benchmark.json.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from pyscf import dft, gto, lib, scf

from msq import units
from msq.decoherence.hyperfine import mulliken_spins
from msq.zfs import assign_centres, distributed_dipolar_zfs, point_dipole_zfs

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import run_biverdazyl as RB  # noqa: E402

OUT = ROOT / "results/zfs"
OUT.mkdir(parents=True, exist_ok=True)
GHZ_PER_CM = units.convert(1.0, "cm-1", "GHz")
EXP = dict(D_cm=0.038, E_cm=0.0016, source="Brook et al., J. Phys. Chem. 100, 2066 (1996)")


def summary(r):
    return dict(D_ghz=r["D_ghz"], E_ghz=r["E_ghz"], D_cm=r["D_ghz"] / GHZ_PER_CM, E_cm=r["E_ghz"] / GHZ_PER_CM)


def biverdazyl():
    sym, xyz0, quad, m = RB.start_geometry()
    side = RB.side_of(m, quad[1], quad[2])
    lines = (ROOT / "results/biverdazyl/opt_triplet_B3LYP.xyz").read_text().splitlines()[2:]
    xyz = np.array([[float(v) for v in l.split()[1:]] for l in lines])
    target0 = RB.dihedral(*xyz[list(quad)])
    halves = [[i for i in range(len(sym)) if i not in side], sorted(side)]
    rows = []
    for twist in (0, 30, 60):
        g = RB.set_dihedral(xyz, quad, side, target0 + twist)
        mol = gto.M(atom=RB.atom_str(sym, g), basis="6-31g(d,p)", cart=True, spin=2, verbose=0, max_memory=3000)
        mf = dft.UKS(mol, xc="b3lypg").density_fit(auxbasis="def2-universal-jkfit")
        t = time.time(); mf.kernel()
        s = mulliken_spins(mol, mf.make_rdm1())
        dist = distributed_dipolar_zfs(g, s, halves)
        pd = point_dipole_zfs(g, s, halves)
        row = dict(twist=twist, scf_s=time.time() - t, spin_halves=[float(s[h].sum()) for h in halves],
                   distributed=summary(dist), point=dict(**summary(pd), r=pd["r_angstrom"]))
        print(json.dumps(row), flush=True)
        rows.append(row)
    return rows


def one_c():
    chk = ROOT / "results/bs_dft/1c_UM06_B3LYP.hs.chk"
    mol = lib.chkfile.load_mol(str(chk)); d = lib.chkfile.load(str(chk), "scf")
    s = mulliken_spins(mol, scf.uhf.make_rdm1(d["mo_coeff"], d["mo_occ"]))
    X = mol.atom_coords(unit="Angstrom")
    from msq.supplement import get_geometry, no_spin_centres
    gg = get_geometry(ROOT / "sources/papers/qua24981-sup-0001-suppinfo.doc", "1(c)", "UM06")
    core = [list(p) for p in no_spin_centres(gg)]
    centres = assign_centres(X, s, core)
    dist = distributed_dipolar_zfs(X, s, centres)
    pd = point_dipole_zfs(X, s, core)
    row = dict(centres=centres, spin_centres=[float(s[c].sum()) for c in centres],
               distributed=summary(dist), point_NO=dict(**summary(pd), r=pd["r_angstrom"]),
               tensor_ghz=dist["tensor_ghz"].tolist())
    print(json.dumps({k: v for k, v in row.items() if k != "tensor_ghz"}), flush=True)
    return row


if __name__ == "__main__":
    res = dict(experiment=EXP, one_c=one_c(), biverdazyl=biverdazyl())
    (OUT / "zfs_benchmark.json").write_text(json.dumps(res, indent=1))
    print("done")
