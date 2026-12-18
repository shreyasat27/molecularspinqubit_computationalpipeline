"""Spin-spin zero-field splitting of a biradical triplet from the DFT spin density.

Full McWeeny-Mizuno D needs the 4-index dipolar integrals; pyscf-properties builds
them in memory (nao^4 x 9), which is ~10^12 bytes already for a 30-atom molecule.
For two *localised* radical centres the intra-centre terms cancel against
exchange (no self-interaction of a singly occupied orbital), and D is dominated by
the dipolar interaction between the two centres.  We evaluate that with
distributed point dipoles: every atom of centre a against every atom of centre b,
weighted by its Mulliken spin population normalised per centre.

    T_eff = sum_{i in a, j in b} w_i w_j T(r_ij),   sum_a w = sum_b w = 1
    D_t   = T_eff / 2                                (S = 1, S.D.S convention)

Compared with a single point dipole this keeps the shape and delocalisation of the
spin density over each centre.  It still omits the on-site anisotropic and
exchange terms and any spin-orbit D (negligible for light atoms).
"""
from __future__ import annotations

import numpy as np

from . import units
from .hamiltonian import dipolar_tensor, zfs_from_tensor


def centre_weights(spin_pop, centre: list[int]) -> np.ndarray:
    w = np.asarray(spin_pop, float)[centre]
    return w / w.sum()


def distributed_dipolar_zfs(xyz_angstrom, spin_pop, centres: list[list[int]], g: float = units.G_E) -> dict:
    """D, E (GHz) and the tensor from distributed point dipoles between two centres."""
    if len(centres) != 2:
        raise ValueError("needs exactly two radical centres")
    X = np.asarray(xyz_angstrom, float)
    a, b = centres
    wa, wb = centre_weights(spin_pop, a), centre_weights(spin_pop, b)
    T = np.zeros((3, 3))
    for i, wi in zip(a, wa):
        for j, wj in zip(b, wb):
            T += wi * wj * dipolar_tensor((X[j] - X[i]) / 10.0, g, g)
    Dt = T / 2.0
    D, E, R = zfs_from_tensor(Dt)
    return dict(D_ghz=D, E_ghz=E, tensor_ghz=Dt, frame=R)


def point_dipole_zfs(xyz_angstrom, spin_pop, centres: list[list[int]], g: float = units.G_E) -> dict:
    """Single point dipole between the spin-weighted centroids of the two centres."""
    X = np.asarray(xyz_angstrom, float)
    p = [np.average(X[c], axis=0, weights=np.abs(np.asarray(spin_pop)[c])) for c in centres]
    Dt = dipolar_tensor((p[1] - p[0]) / 10.0, g, g) / 2.0
    D, E, R = zfs_from_tensor(Dt)
    return dict(D_ghz=D, E_ghz=E, tensor_ghz=Dt, frame=R, r_angstrom=float(np.linalg.norm(p[1] - p[0])))


def assign_centres(xyz_angstrom, spin_pop, core: list[list[int]], min_spin: float = 0.01) -> list[list[int]]:
    """Extend core centres (e.g. N-O atoms) with every atom carrying |spin| > min_spin,
    each assigned to the centre whose nearest core atom is closest."""
    X = np.asarray(xyz_angstrom, float)
    s = np.asarray(spin_pop, float)
    out = [list(c) for c in core]
    taken = {i for c in core for i in c}
    for i in range(len(X)):
        if i in taken or abs(s[i]) <= min_spin:
            continue
        d = [min(np.linalg.norm(X[i] - X[j]) for j in c) for c in core]
        out[int(np.argmin(d))].append(i)
    return [sorted(c) for c in out]
