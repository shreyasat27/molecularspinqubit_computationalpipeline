"""Broken-symmetry DFT exchange coupling with PySCF (Yamaguchi formula).

Procedure for a diradical with two unpaired electrons:
1. High-spin (triplet, 2S = 2) UKS.
2. Localise the two singly-occupied alpha orbitals of the triplet (Boys), giving
   phi_A and phi_B on the two radical sites.
3. Broken-symmetry guess: alpha occupies core + phi_A, beta occupies core + phi_B.
   UKS with 2S = 0 from that density.
4. J = (E_BS - E_HS) / (<S^2>_HS - <S^2>_BS)   for H = -2J S1.S2.

Choices that matter for comparison with Gaussian 09 results (IJQC 2015):
* 6-31G(d,p) in Gaussian uses Cartesian d functions (6D) -> `cart=True`.
* Gaussian's B3LYP uses VWN(III) -> PySCF "B3LYPG".
Both are recorded in the result.
"""
from __future__ import annotations

import json
import time
from dataclasses import asdict, dataclass, field

import numpy as np

from .. import units

GAUSSIAN_XC = {"b3lyp": "b3lypg"}   # map to the Gaussian-09 definition


@dataclass
class SCFResult:
    label: str
    spin2S: int
    energy: float
    s2: float
    converged: bool
    cycles: int
    seconds: float
    site_spins: dict = field(default_factory=dict)


@dataclass
class BSResult:
    system: str
    xc: str
    xc_pyscf: str
    basis: str
    cart: bool
    density_fit: bool
    grid_level: int
    hs: SCFResult
    bs: SCFResult
    J_cm: float
    J_ghz: float
    gap_2J_ghz: float
    notes: list = field(default_factory=list)

    def to_json(self) -> str:
        return json.dumps(asdict(self), indent=2)


def build_mol(atom: str, basis: str = "6-31g(d,p)", cart: bool = True, charge: int = 0, spin: int = 2,
              verbose: int = 0, max_memory: int = 4000):
    from pyscf import gto
    return gto.M(atom=atom, basis=basis, cart=cart, charge=charge, spin=spin, verbose=verbose,
                 max_memory=max_memory, unit="Angstrom")


def _uks(mol, xc, density_fit, grid_level, conv_tol, max_cycle, auxbasis=None):
    from pyscf import dft
    mf = dft.UKS(mol)
    mf.xc = xc
    mf.grids.level = grid_level
    mf.conv_tol = conv_tol
    mf.max_cycle = max_cycle
    if density_fit:
        mf = mf.density_fit(auxbasis=auxbasis)
    return mf


def _site_spins(mol, mf, sites: dict[str, list[int]] | None) -> dict:
    if not sites:
        return {}
    from pyscf.scf import uhf
    dm = mf.make_rdm1()
    _, chg = uhf.mulliken_spin_pop(mol, dm, s=mf.get_ovlp(), verbose=0)
    spin_pop = chg  # mulliken_spin_pop returns (pop, spin per atom)
    return {k: float(np.sum(spin_pop[v])) for k, v in sites.items()}


def magnetic_orbitals(mf_hs):
    """(localised pair of singly occupied orbitals, paired alpha orbitals, beta orbitals) of a triplet UKS.

    The pair is the part of the occupied alpha space with no beta partner (corresponding orbitals), not
    simply the two highest alpha orbitals, which need not be the radical ones.  It is then rotated to put
    the two orbital centres as far apart as possible.  The rotation is scanned rather than iterated:
    an iterative Boys localisation can stay stuck on the fully delocalised pair, a stationary point.
    """
    mol = mf_hs.mol
    mo_a, mo_b = mf_hs.mo_coeff
    occ_a, occ_b = mf_hs.mo_occ
    a, b = mo_a[:, occ_a > 0], mo_b[:, occ_b > 0]
    if a.shape[1] - b.shape[1] != 2:
        raise ValueError("high-spin reference must be a triplet")
    o = a.T @ mol.intor_symmetric("int1e_ovlp") @ b
    _, U = np.linalg.eigh(o @ o.T)                       # ascending: the two unpaired orbitals come first
    pair, core_a = a @ U[:, :2], a @ U[:, 2:]
    r = np.einsum("pi,xpq,qj->xij", pair, mol.intor_symmetric("int1e_r"), pair)
    t = np.linspace(0, np.pi / 2, 181)
    half, cross = (r[:, 0, 0] - r[:, 1, 1]) / 2, r[:, 0, 1]
    sep = np.linalg.norm(np.outer(np.cos(2 * t), half) + np.outer(np.sin(2 * t), cross), axis=1)
    c, q = np.cos(t[np.argmax(sep)]), np.sin(t[np.argmax(sep)])
    return pair @ np.array([[c, -q], [q, c]]), core_a, b


def bs_guess_from_hs(mf_hs, mol_bs=None):
    """Alpha: paired orbitals + localised SOMO A; beta: paired orbitals + localised SOMO B."""
    loc, core_a, core_b = magnetic_orbitals(mf_hs)
    ca = np.hstack([core_a, loc[:, [0]]])
    cb = np.hstack([core_b, loc[:, [1]]])
    return np.array([ca @ ca.T, cb @ cb.T]), loc


def _dm_from_chk(path: str, mol, mf, log=print, e_max: float | None = None):
    """Density matrix from a PySCF checkpoint, or None if absent or for a different molecule/basis."""
    from pathlib import Path
    from pyscf import lib
    if not Path(path).exists():
        return None
    try:
        m = lib.chkfile.load_mol(path)
        d = lib.chkfile.load(path, "scf")
    except Exception as e:  # noqa: BLE001
        log(f"restart: cannot read {path} ({e}); starting fresh"); return None
    if (m.natm != mol.natm or m.nao != mol.nao or m.spin != mol.spin
            or np.abs(m.atom_coords() - mol.atom_coords()).max() > 1e-6):
        log(f"restart: {path} is for a different molecule/basis/spin; starting fresh"); return None
    if e_max is not None and float(d["e_tot"]) > e_max:
        log(f"restart: {path} holds an excited state; starting fresh"); return None
    log(f"restart: initial density from {Path(path).name}")
    return mf.make_rdm1(d["mo_coeff"], d["mo_occ"])


def run_bs(atom: str, xc: str, system: str = "", basis: str = "6-31g(d,p)", cart: bool = True,
           density_fit: bool = True, grid_level: int = 3, conv_tol: float = 1e-9, max_cycle: int = 200,
           sites: dict[str, list[int]] | None = None, verbose: int = 0, max_memory: int = 4000,
           chkfile: str | None = None, auxbasis: str | None = None, stability: bool = False,
           restart: bool = False, log=print) -> BSResult:
    xc_p = GAUSSIAN_XC.get(xc.lower(), xc.lower())

    # high-spin triplet
    mol_hs = build_mol(atom, basis, cart, spin=2, verbose=verbose, max_memory=max_memory)
    mf = _uks(mol_hs, xc_p, density_fit, grid_level, conv_tol, max_cycle, auxbasis)
    if chkfile:
        mf.chkfile = chkfile + ".hs.chk"
    t0 = time.time()
    dm_hs = _dm_from_chk(chkfile + ".hs.chk", mol_hs, mf, log) if (restart and chkfile) else None
    e_hs = mf.kernel(dm0=dm_hs) if dm_hs is not None else mf.kernel()
    if not mf.converged:   # second-order fallback
        mf = mf.newton(); e_hs = mf.kernel(mf.mo_coeff, mf.mo_occ)
    hs = SCFResult("HS", 2, float(e_hs), float(mf.spin_square()[0]), bool(mf.converged),
                   int(getattr(mf, "cycles", -1)), time.time() - t0, _site_spins(mol_hs, mf, sites))
    log(f"[{system} {xc}] HS E = {e_hs:.8f}  <S2> = {hs.s2:.4f}  conv={hs.converged}  {hs.seconds:.0f}s")

    # broken symmetry
    mol_bs = build_mol(atom, basis, cart, spin=0, verbose=verbose, max_memory=max_memory)
    dm0, _ = bs_guess_from_hs(mf, mol_bs)
    mfb = _uks(mol_bs, xc_p, density_fit, grid_level, conv_tol, max_cycle, auxbasis)
    if restart and chkfile:   # resume from the last saved BS iterate (kept only if it is a BS state)
        dm_bs = _dm_from_chk(chkfile + ".bs.chk", mol_bs, mfb, log, e_max=e_hs + 0.01)
        if dm_bs is not None:
            dm0 = dm_bs
    if chkfile:
        mfb.chkfile = chkfile + ".bs.chk"
    t0 = time.time()
    e_bs = mfb.kernel(dm0=dm0)
    if not mfb.converged:
        mfb = mfb.newton(); e_bs = mfb.kernel(mfb.mo_coeff, mfb.mo_occ)
    if stability:   # follow internal instabilities to a lower BS solution
        for _ in range(5):
            mo_new, _, stable, _ = mfb.stability(return_status=True)
            if stable:
                break
            dm_new = mfb.make_rdm1(mo_new, mfb.mo_occ)
            e_old, e_bs = e_bs, mfb.kernel(dm0=dm_new)
            log(f"[{system} {xc}] BS instability followed: E = {e_bs:.8f}")
            if e_old - e_bs < 10 * conv_tol:   # flat mode (e.g. spin rotation of uncoupled radicals)
                log(f"[{system} {xc}] following it gained {e_old - e_bs:.1e} Eh (< 10x SCF tolerance): stopping")
                break
    bs = SCFResult("BS", 0, float(e_bs), float(mfb.spin_square()[0]), bool(mfb.converged),
                   int(getattr(mfb, "cycles", -1)), time.time() - t0, _site_spins(mol_bs, mfb, sites))
    log(f"[{system} {xc}] BS E = {e_bs:.8f}  <S2> = {bs.s2:.4f}  conv={bs.converged}  {bs.seconds:.0f}s")

    notes = []
    if bs.s2 < 0.5:
        notes.append("BS <S2> < 0.5: collapsed towards closed shell; J unreliable")
    if e_bs - e_hs > 0.01:
        notes.append(f"BS energy {1000*(e_bs-e_hs):.1f} mEh ABOVE the triplet: probably an excited "
                     "broken-symmetry solution; J unreliable")
    if abs(hs.s2 - 2.0) > 0.1:
        notes.append(f"HS spin contamination {hs.s2 - 2:.3f}")
    J = units.yamaguchi_J(e_bs, e_hs, hs.s2, bs.s2)
    if density_fit:
        notes.append(f"density fitting, auxbasis={auxbasis or 'PySCF default'}")
    res = BSResult(system, xc, xc_p, basis, cart, density_fit, grid_level, hs, bs, float(J),
                   float(units.convert(J, "cm-1", "GHz")), float(units.st_gap(J, "cm-1", "GHz")), notes)
    log(f"[{system} {xc}] J = {J:.3f} cm-1  (2J = {res.gap_2J_ghz:.1f} GHz)  {notes}")
    return res
