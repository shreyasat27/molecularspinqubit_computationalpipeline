"""g tensor (and full DFT hyperfine) with pyscf-properties (pinned commit 4eee5a4).

    OMP_NUM_THREADS=1 .venv/bin/python scripts/gtensor.py tempo   # benchmark vs experiment
    OMP_NUM_THREADS=1 .venv/bin/python scripts/gtensor.py 1c      # 1(c) triplet, saved wavefunction

Benchmark: TEMPO, experimental g = (2.00955, 2.00632, 2.00240), A(14N) = (19.2, 19.2, 98.1) MHz,
as tabulated by Gurgenidze, Krylov & Takahashi, J. Phys. Chem. Lett. 16, 5906 (2025),
doi:10.1021/acs.jpclett.5c00677 (their CCSD: 2.01020, 2.00643, 2.00229).

Three spin-orbit treatments are compared on TEMPO (common gauge at the spin centroid):
  koseki: 1e SOC with Koseki effective charges, no 2e term (cheap; used for 1(c) if it agrees)
  somf  : 1e SOC with bare charges + spin-orbit mean-field 2e term
  full  : 1e SOC with bare charges + 2e SSO+SOO.  On H2NO this cancels 67 % of the 1e term,
          against 23 % for SSO alone and 20 % for SOMF, so its SOO part looks over-weighted.
Both use coupled-perturbed (CPKS) response.  Diamagnetic 2e terms are omitted (small).
"""
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
from pyscf import dft, gto, lib, scf

warnings.filterwarnings("ignore", message="Module .* is under testing")
warnings.filterwarnings("ignore", message="Module .* is not fully tested")
from msq.dft.properties import g_principal, gen_vind, run_g, run_hfc, spin_centroid  # noqa: E402,F401

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/gtensor"
OUT.mkdir(parents=True, exist_ok=True)
LOG = OUT / "run.log"
G_EXP_TEMPO = (2.00955, 2.00632, 2.00240)
A_EXP_TEMPO_N = (19.2, 19.2, 98.1)


def log(msg):
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {msg}"
    print(line, flush=True)
    LOG.open("a").write(line + "\n")


def tempo_geometry():
    """UB3LYP/6-31G(d) doublet optimisation from an RDKit/UFF start (cached)."""
    xyzf = OUT / "tempo_opt_B3LYP.xyz"
    if xyzf.exists():
        return xyzf.read_text()
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from pyscf.geomopt.geometric_solver import optimize
    m = Chem.AddHs(Chem.MolFromSmiles("CC1(C)CCCC(C)(C)N1[O]"))
    AllChem.EmbedMolecule(m, randomSeed=7)
    AllChem.UFFOptimizeMolecule(m, maxIters=2000)
    atom = [(a.GetSymbol(), p) for a, p in zip(m.GetAtoms(), m.GetConformer().GetPositions())]
    mol = gto.M(atom=atom, basis="6-31g*", cart=True, spin=1, verbose=3)
    mf = dft.UKS(mol, xc="b3lypg").density_fit()
    t = time.time()
    mol_eq = optimize(mf, maxsteps=100)
    log(f"TEMPO optimisation done in {time.time() - t:.0f}s")
    lines = [f"{mol_eq.natm}", "TEMPO UB3LYP(VWN3)/6-31G(d) cart, DF"]
    for i in range(mol_eq.natm):
        x, y, z = mol_eq.atom_coord(i, unit="Angstrom")
        lines.append(f"{mol_eq.atom_symbol(i)} {x:.6f} {y:.6f} {z:.6f}")
    txt = "\n".join(lines) + "\n"
    xyzf.write_text(txt)
    return txt


def scf_from_xyz(xyz, basis, spin, xc="b3lypg"):
    atom = "\n".join(xyz.strip().splitlines()[2:])
    mol = gto.M(atom=atom, basis=basis, cart=True, spin=spin, verbose=3, max_memory=3000)
    mf = dft.UKS(mol, xc=xc)          # no density fitting: response terms then match the SCF
    mf.conv_tol = 1e-10
    mf.kernel()
    return mf


def main_tempo():
    xyz = tempo_geometry()
    res = dict(meta=dict(system="TEMPO", geometry="UB3LYP(VWN3)/6-31G(d) cart opt",
                         xc="B3LYP (VWN3)", g_exp=G_EXP_TEMPO, A_exp_N=A_EXP_TEMPO_N,
                         exp_source="Gurgenidze, Krylov & Takahashi, JPCL 16, 5906 (2025), Table 1"),
               runs=[])
    for basis in ("6-31g(d,p)",):
        t = time.time()
        mf = scf_from_xyz(xyz, basis, spin=1)
        log(f"TEMPO {basis}: E = {mf.e_tot:.8f}, <S2> = {mf.spin_square()[0]:.4f}, {time.time() - t:.0f}s")
        iN = [i for i in range(mf.mol.natm) if mf.mol.atom_symbol(i) == "N"]
        A = run_hfc(mf, iN)
        log(f"TEMPO {basis}: A(14N) principal = {np.round(A[0]['principal'], 2)} MHz (expt {A_EXP_TEMPO_N})")
        for mode in ("koseki", "somf", "full"):
            r = run_g(mf, mode)
            r.update(basis=basis, A_N=A)
            res["runs"].append(r)
            log(f"TEMPO {basis} {mode}: g = {np.round(r['principal'], 5)}  ({r['seconds']:.0f}s)  "
                f"expt {G_EXP_TEMPO}")
            (OUT / "tempo.json").write_text(json.dumps(res, indent=1))
    log("tempo done")


def main_1c():
    chk = ROOT / "results/bs_dft/1c_UM06_B3LYP.hs.chk"
    mol = lib.chkfile.load_mol(str(chk))
    mol.verbose = 4
    mol.max_memory = 3000
    d = lib.chkfile.load(str(chk), "scf")
    mf = dft.UKS(mol, xc="b3lypg").density_fit(auxbasis="def2-universal-jkfit")
    mf.mo_coeff, mf.mo_occ, mf.mo_energy, mf.e_tot = d["mo_coeff"], d["mo_occ"], d["mo_energy"], d["e_tot"]
    mf.converged = True
    log(f"1(c): loaded triplet UB3LYP wavefunction, E = {mf.e_tot:.8f}, nao = {mol.nao_nr()}")
    A = run_hfc(mf, list(range(mol.natm)))
    log("1(c): full DFT hyperfine done (FC + spin dipolar)")
    res = dict(meta=dict(system="1(c) triplet", geometry="SI UM06", xc="B3LYP (VWN3)", basis="6-31G(d,p) cart",
                         density_fit="def2-universal-jkfit",
                         method="Koseki effective-charge 1e SOC, CPKS, common gauge at spin centroid"),
               hyperfine=A)
    (OUT / "g_1c.json").write_text(json.dumps(res, indent=1))
    r = run_g(mf, "koseki")
    res["g"] = r
    (OUT / "g_1c.json").write_text(json.dumps(res, indent=1))
    log(f"1(c) koseki: g = {np.round(r['principal'], 5)}, g_iso = {r['g_iso']:.5f} ({r['seconds']:.0f}s)")
    log("1c done")


if __name__ == "__main__":
    {"tempo": main_tempo, "1c": main_1c}[sys.argv[1]]()
