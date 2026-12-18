"""CCE Hahn-echo T2 of the 1(c) triplet qubit (m_S = -1 <-> 0), X band.

    .venv/bin/python scripts/cce_1c.py

Bath: 1(c) 1H and 14N with DFT hyperfine (results/hyperfine_1c.json), plus a glassy
1:1 water:glycerol solvent either protonated (111.4 M 1H) or fully deuterated
(111.4 M 2H), placed at random >= r_excl from every solute atom, with
distributed point-dipole hyperfine from the DFT Mulliken spin populations.
ZFS: point-dipole D tensor between the two N-O midpoints (as in notebook 02).
Three orientations of the molecule relative to B; three random solvents each.
13C (1.1 %) is neglected.  The 14N nuclei are EXCLUDED from the T2 bath: with the
tilted ZFS they produce deep coherent ESEEM (checked separately), not
irreversible decay, and the model lacks their on-site anisotropic hyperfine and
quadrupole couplings, so their modulation would not be quantitative anyway.
Hyperfine is used in the SECULAR approximation (A_zz only) to obtain the decoherence
envelope without ESEEM; on the TEMPO benchmark this changes T2 by 0.3 %.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from msq.decoherence.cce import hahn_echo_center, _fit
from msq.decoherence.hyperfine import bath_point_dipolar
from msq.decoherence.solvent import PROTONS_GLYCEROL_WATER_M, random_shell
from msq.hamiltonian import dipolar_tensor
from msq.supplement import get_geometry, no_spin_centres

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/cce"
SI = ROOT / "sources/papers/qua24981-sup-0001-suppinfo.doc"
B = 0.34
R_MAX = 20.0

hfj = json.loads((ROOT / "results/hyperfine_1c.json").read_text())
nuc = hfj["nuclei"]
g = get_geometry(SI, "1(c)", "UM06")
xyz_all = np.array([[float(v) for v in l.split()[1:4]] for l in g.xyz().splitlines()[2:] if l.strip()])
(n1, o1), (n2, o2) = no_spin_centres(g)
cA, cB = (xyz_all[n1] + xyz_all[o1]) / 2, (xyz_all[n2] + xyz_all[o2]) / 2
centre = (cA + cB) / 2
r_ab = cB - cA
# spin populations for solvent point dipoles (all atoms of the solute with |rho| > 0.01)
spin_pop = {r["index"]: r["spin_pop"] for r in nuc}
# O atoms are not in `nuc` (no magnetic isotope) -> take their spin from the BS-DFT triplet json
bsj = json.loads((ROOT / "results/bs_dft/1c_UM06_B3LYP.json").read_text())


def zfs_lab(R):
    T = dipolar_tensor((R @ r_ab) / 10.0, 2.0023, 2.0023)      # GHz, interspin tensor
    return T / 2.0                                              # S.D.S convention (notebook 02)


def spin_sources():
    """Mulliken spins on all solute atoms, recomputed from the saved triplet density."""
    from pyscf import lib, scf
    from msq.decoherence.hyperfine import mulliken_spins
    chk = str(ROOT / "results/bs_dft/1c_UM06_B3LYP.hs.chk")
    mol = lib.chkfile.load_mol(chk); d = lib.chkfile.load(chk, "scf")
    s = mulliken_spins(mol, scf.uhf.make_rdm1(d["mo_coeff"], d["mo_occ"]))
    keep = np.abs(s) > 0.01
    return xyz_all[keep] - centre, s[keep]


def build(seed, solvent, r_excl, R, include_N=False):
    mol_nuc = [r for r in nuc if include_N or r["isotope"] != "14N"]
    xyz_m = np.array([r["xyz"] for r in mol_nuc]) - centre
    iso_m = [r["isotope"] for r in mol_nuc]
    A_m = np.array([r["A"] for r in mol_nuc])
    parts_x, parts_i, parts_A = [xyz_m], iso_m, [A_m]
    if solvent in ("H", "D"):
        sol = random_shell(PROTONS_GLYCEROL_WATER_M, 0.0, R_MAX, seed=seed)
        tree = cKDTree(xyz_all - centre)
        far = tree.query(sol)[0] >= r_excl
        sol = sol[far]
        iso_s = ["1H" if solvent == "H" else "2H"] * len(sol)
        sx, sp = SPIN_SRC
        parts_x.append(sol); parts_i = parts_i + iso_s
        parts_A.append(bath_point_dipolar(sol, iso_s, sx, sp, S=1.0))
    X = np.vstack(parts_x); A = np.concatenate(parts_A)
    # rotate molecule + bath + tensors into the lab frame (B along z)
    X = X @ R.T
    A = np.einsum("ij,njk,lk->nil", R, A, R)
    return X, parts_i, A


def run(solvent, orient, seeds, r_excl=2.5, r_dip=6.0, order=2, t=None):
    t = np.linspace(0, 30, 61) if t is None else t
    Ls, t0 = [], time.time()
    for o in orient:
        R = Rotation.from_rotvec(o).as_matrix()
        for s in seeds:
            X, iso, A = build(s, solvent, r_excl, R)
            res = hahn_echo_center(X, iso, A, B, t, spin=1.0, zfs_ghz=zfs_lab(R), alpha=0, beta=1,
                                   order=order, r_bath=R_MAX, r_dipole=r_dip, secular=True)
            Ls.append(np.abs(res.coherence))
    L = np.mean(Ls, axis=0)
    T2, n = _fit(t, L)
    out = dict(solvent=solvent, r_excl=r_excl, r_dipole=r_dip, order=order, n_orient=len(orient), n_seeds=len(seeds),
               n_bath=len(iso), T2_us=T2, stretch=n, seconds=time.time() - t0, t_us=t.tolist(), L=L.tolist(),
               spread=[float(np.min(Ls, axis=0)[-1]), float(np.max(Ls, axis=0)[-1])])
    print(f"solvent={solvent} r_excl={r_excl} r_dip={r_dip} order={order} orient={len(orient)} seeds={len(seeds)} "
          f"N={len(iso)}  T2={T2 and round(T2, 2)} us  n={n and round(n, 2)}  {out['seconds']:.0f}s", flush=True)
    return out


SPIN_SRC = None
if __name__ == "__main__":
    SPIN_SRC = spin_sources()
    # z: inter-spin axis along B? r_ab is not along z in the SI frame, so use three generic rotations
    ORIENT = [np.zeros(3), np.array([np.pi / 2, 0, 0]), np.array([0, np.pi / 2, 0])]
    if "quick" in sys.argv:
        run("H", ORIENT[:1], [0]); sys.exit()
    # NOTE: res[0] ("none") = molecule protons only, i.e. perdeuterated solvent without its 2H
    res = [run("none", ORIENT, [0]),
           run("D", ORIENT, [0, 1], t=np.linspace(0, 60, 61)),
           run("H", ORIENT, [0, 1, 2]),
           run("H", ORIENT, [0, 1, 2], r_excl=2.0),
           run("H", ORIENT, [0, 1, 2], r_excl=3.0),
           run("H", ORIENT[:1], [0, 1, 2], r_dip=8.0)]
    (OUT / "cce_1c.json").write_text(json.dumps(res, indent=1))
    print("done")
