"""14N ESEEM of the 1(c) triplet qubit: full DFT hyperfine + DFT quadrupole.

    OMP_NUM_THREADS=1 .venv/bin/python scripts/eseem_1c.py

The T2 calculation excludes 14N because it modulates the echo coherently instead of
decaying it.  Here only the 14N nuclei are kept, with their full hyperfine tensors
(Fermi contact + spin dipolar, including the on-site anisotropy, from
results/screen/1c_UM06/hyperfine.json) and quadrupole tensors from the DFT electric
field gradient (pyscf-properties EFG, total density of the UB3LYP triplet;
Q(14N) = 20.44 mb as tabulated in PyCCE).  No secular approximation: the
pseudo-secular terms produce the modulation.  Central spin: S = 1 with the
distributed-dipole ZFS tensor, qubit m_S = -1 <-> 0 (eigenstates 0, 1), as in the T2
step.  Three molecular orientations.

Output: results/eseem/eseem_1c.json with the echo traces and the modulation depth
k = 1 - min_t |L(t)| at X band (0.34 T) and Q band (1.2 T), with and without the
quadrupole.
"""
import json
import time
import warnings
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from msq.decoherence.cce import hahn_echo_center
from msq.pipeline import ROOT

warnings.filterwarnings("ignore")
SCR = ROOT / "results/screen/1c_UM06"
OUT = ROOT / "results/eseem"
OUT.mkdir(parents=True, exist_ok=True)
EFG_KHZ_PER_BARN_AU = 234965.60186250674       # pycce.constants.EFG_CONVERSION
Q_14N_BARN = 0.02044                           # pycce isotope table (Stone)


def efg_tensors(n_idx):
    from pyscf import lib, scf
    from pyscf.prop.efg import rhf as efg
    mol = lib.chkfile.load_mol(str(SCR / "hs.chk")); d = lib.chkfile.load(str(SCR / "hs.chk"), "scf")
    dm = scf.uhf.make_rdm1(d["mo_coeff"], d["mo_occ"])
    mf = scf.UHF(mol)
    mf.verbose = 0
    return np.asarray(efg.kernel(mf, efg_nuc=n_idx, dm=dm[0] + dm[1]))      # a.u.


def main():
    hf = json.loads((SCR / "hyperfine.json").read_text())["nuclei"]
    scf_ = json.loads((SCR / "scf.json").read_text())
    zfs = np.array(json.loads((SCR / "zfs.json").read_text())["tensor_ghz"])
    from pyscf import lib
    mol = lib.chkfile.load_mol(str(SCR / "hs.chk"))
    X = mol.atom_coords(unit="Angstrom")
    s = np.array(scf_["spin_pop"]); w = np.abs(s)
    centre = (X * w[:, None]).sum(0) / w.sum()
    N = [r for r in hf if r["isotope"] == "14N"]
    idx = [r["atom"] for r in N]
    A = np.array([r["A"] for r in N])
    t = time.time()
    V = efg_tensors(idx)
    Q = Q_14N_BARN * V * EFG_KHZ_PER_BARN_AU / 2.0                               # I = 1: 2I(2I-1) = 2
    Cq = [float(Q_14N_BARN * np.max(np.abs(np.linalg.eigvalsh(v))) * EFG_KHZ_PER_BARN_AU / 1e3) for v in V]
    print(f"EFG done ({time.time() - t:.0f} s); e2qQ/h (MHz): {np.round(Cq, 2)}", flush=True)
    xyz = X[idx] - centre
    orient = [np.zeros(3), np.array([np.pi / 2, 0, 0]), np.array([0, np.pi / 2, 0])]
    tt = np.linspace(0, 4.0, 161)
    res = dict(nuclei=[dict(atom=i, A_principal=r["principal"], e2qQ_MHz=c) for i, r, c in zip(idx, N, Cq)],
               runs=[])
    for B, band in ((0.34, "X"), (1.2, "Q")):
        for withQ in (False, True):
            Ls = []
            for o in orient:
                R = Rotation.from_rotvec(o).as_matrix()
                Ar = np.einsum("ij,njk,lk->nil", R, A, R)
                Qr = np.einsum("ij,njk,lk->nil", R, Q, R) if withQ else None
                r = hahn_echo_center(xyz @ R.T, ["14N"] * len(idx), Ar, B, tt, spin=1.0, zfs_ghz=R @ zfs @ R.T,
                                     alpha=0, beta=1, order=2, r_bath=30.0, r_dipole=12.0, secular=False, Q_khz=Qr)
                Ls.append(np.abs(r.coherence))
            k = [float(1 - L.min()) for L in Ls]
            row = dict(band=band, B_T=B, quadrupole=withQ, depth_per_orientation=k, depth_mean=float(np.mean(k)),
                       t_us=tt.tolist(), L=[L.tolist() for L in Ls])
            res["runs"].append(row)
            print(f"{band} band, quadrupole={withQ}: modulation depth {np.round(k, 3)} (mean {np.mean(k):.3f})", flush=True)
    (OUT / "eseem_1c.json").write_text(json.dumps(res, indent=1))
    print("done")


if __name__ == "__main__":
    main()
