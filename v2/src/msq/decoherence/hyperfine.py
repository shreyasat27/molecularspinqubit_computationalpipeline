"""Hyperfine tensors from a converged PySCF UKS/UHF wavefunction, core PySCF only.

A_k = A_iso,k * 1 + T_k   (MHz), for H = S . A_k . I_k with S the total spin of the state.

* Isotropic (Fermi contact): A_iso = (2 mu0 / 3) g_e mu_B g_N mu_N rho_s(R_k) / (2S h),
  with rho_s = rho_alpha - rho_beta evaluated exactly at the nucleus from the AOs.
  Gaussian basis sets have no nuclear cusp, so A_iso is underestimated for
  standard bases (checked on the H atom in tests).
* Anisotropic: distributed point dipoles.  The Mulliken spin population rho_a of
  each atom is placed at that atom and
      T_k = (mu0/4pi) g_e mu_B g_N mu_N / (2S h) * sum_{a != k} rho_a (3 r r^T - r^2) / r^5.
  The on-site term (a = k) is omitted, so for spin-bearing atoms (the N and O of a
  nitroxide) the large one-centre anisotropic hyperfine is MISSING.  For nuclei
  >= ~2.5 A from the spin density (all protons of 1(c)) the error is small.

The triplet hyperfine tensor is what couples to the total spin S = 1; for a
Delta M_S = 1 qubit transition the nuclear spin sees the same field
difference as for an S = 1/2 radical with this tensor.
"""
from __future__ import annotations

import numpy as np

from .. import units
from ..hamiltonian import NUCLEAR_G

MU0 = 4e-7 * np.pi * 1.00000000055   # CODATA 2018
BOHR = 0.529177210903e-10            # m
DEFAULT_ISOTOPE = {"H": "1H", "C": "13C", "N": "14N", "O": None, "D": "2H"}


def spin_density_at(mol, dm, coords_bohr):
    from pyscf.dft import numint
    ao = numint.eval_ao(mol, np.asarray(coords_bohr, float))
    rs = dm[0] - dm[1]
    return np.einsum("pi,ij,pj->p", ao, rs, ao)    # bohr^-3


def fermi_contact_mhz(rho_bohr3, gN, S):
    rho = rho_bohr3 / BOHR**3
    return (2 * MU0 / 3) * units.G_E * units.MU_B * gN * units.MU_N * rho / (2 * S) / units.H_PLANCK / 1e6


def dipolar_point_mhz(r_vec_angstrom, gN, S):
    r = np.asarray(r_vec_angstrom, float) * 1e-10
    d = np.linalg.norm(r)
    T = (3 * np.outer(r, r) - d**2 * np.eye(3)) / d**5
    return MU0 / (4 * np.pi) * units.G_E * units.MU_B * gN * units.MU_N / (2 * S) / units.H_PLANCK / 1e6 * T


def mulliken_spins(mol, dm, s=None):
    from pyscf.scf import uhf
    if s is None:
        s = mol.intor_symmetric("int1e_ovlp")
    return np.asarray(uhf.mulliken_spin_pop(mol, dm, s=s, verbose=0)[1])


def molecule_hyperfine(mol, dm, S: float, isotopes: dict | None = None):
    """Return list of dicts (index, element, isotope, xyz_A, A_iso, T (3x3), A (3x3)) in MHz."""
    iso_map = dict(DEFAULT_ISOTOPE, **(isotopes or {}))
    xyz_b = mol.atom_coords()
    xyz = xyz_b * BOHR * 1e10
    rho_n = spin_density_at(mol, dm, xyz_b)
    spins = mulliken_spins(mol, dm)
    out = []
    for k in range(mol.natm):
        el = mol.atom_pure_symbol(k)
        iso = iso_map.get(el)
        if iso is None:
            continue
        gN = NUCLEAR_G[iso][1]
        a_iso = fermi_contact_mhz(rho_n[k], gN, S)
        T = np.zeros((3, 3))
        for a in range(mol.natm):
            if a != k and abs(spins[a]) > 1e-4:
                T += spins[a] * dipolar_point_mhz(xyz[k] - xyz[a], gN, S)
        out.append(dict(index=k, element=el, isotope=iso, xyz=xyz[k], A_iso=float(a_iso), T=T,
                        A=a_iso * np.eye(3) + T, spin_pop=float(spins[k])))
    return out


def bath_point_dipolar(xyz_bath, isotopes, spin_xyz, spin_pops, S: float):
    """Distributed point-dipole hyperfine tensors (MHz) for bath nuclei (e.g. solvent)."""
    A = np.zeros((len(xyz_bath), 3, 3))
    for i, (r, iso) in enumerate(zip(np.asarray(xyz_bath), isotopes)):
        gN = NUCLEAR_G[iso][1]
        for p, c in zip(spin_pops, spin_xyz):
            A[i] += p * dipolar_point_mhz(r - c, gN, S)
    return A
