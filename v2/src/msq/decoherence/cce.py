"""Hahn-echo T2 from a nuclear-spin bath with PyCCE (cluster-correlation expansion).

Units here: Angstrom, tesla, microseconds, MHz.  PyCCE itself uses Angstrom,
gauss, milliseconds and kHz; conversion happens only in this module.

The central spin is an effective S = 1/2 qubit (for the 1(c) triplet encoding,
the Delta M_S = +-1 pair behaves as a pseudo-spin whose hyperfine field is that
of the two-electron triplet; that mapping is made explicitly by the caller).

Hyperfine couplings: supply DFT tensors for nuclei near the spin density; nuclei
without a tensor get the point-dipole coupling PyCCE computes from positions.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import curve_fit

from .pycce_compat import import_pycce

T_TO_G = 1e4
US_TO_MS = 1e-3
MHZ_TO_KHZ = 1e3


@dataclass
class EchoResult:
    times_us: np.ndarray      # total echo time 2*tau
    coherence: np.ndarray
    T2_us: float | None
    stretch: float | None
    settings: dict


def make_bath(xyz_angstrom, isotopes, A_mhz=None, Q_khz=None):
    """Q_khz: optional (N, 3, 3) quadrupole tensors (H_Q = I.Q.I, kHz); zeros for I = 1/2."""
    pc = import_pycce()
    xyz = np.asarray(xyz_angstrom, float)
    bath = pc.BathArray((len(xyz),), names=list(isotopes))
    bath.xyz = xyz
    if A_mhz is not None:
        A = np.asarray(A_mhz, float)
        if A.ndim == 1:
            A = A[:, None, None] * np.eye(3)
        bath.A = A * MHZ_TO_KHZ
    if Q_khz is not None:
        bath.Q = np.asarray(Q_khz, float)
    return bath


def _fit(t, L):
    def f(t, T2, n):
        return np.exp(-(t / T2) ** n)
    y = np.abs(L)
    try:
        ok = y > 0.02
        p, _ = curve_fit(f, t[ok], y[ok], p0=[t[np.argmin(np.abs(y - 1 / np.e))] or t[-1], 2.0],
                         bounds=([1e-6, 0.5], [1e9, 4.0]), maxfev=20000)
        return float(p[0]), float(p[1])
    except Exception:
        return None, None


def hahn_echo(xyz_angstrom, isotopes, B_tesla: float, times_us, A_mhz=None, order: int = 2,
              r_bath: float = 20.0, r_dipole: float = 8.0, center=(0.0, 0.0, 0.0),
              gyro_ghz_per_T: float | None = None) -> EchoResult:
    """Hahn-echo coherence |L(2 tau)| of a central S = 1/2 at `center`.

    `times_us` are total echo times 2*tau.  Bath spins beyond r_bath are dropped;
    clusters are built from pairs closer than r_dipole.
    """
    pc = import_pycce()
    bath = make_bath(np.asarray(xyz_angstrom) - np.asarray(center), isotopes, A_mhz)
    kw = {}
    if gyro_ghz_per_T is not None:
        # PyCCE gyro in rad / ms / G;  f = gamma B / 2pi
        kw["gyro"] = -2 * np.pi * gyro_ghz_per_T * 1e9 * 1e-3 / T_TO_G
    calc = pc.Simulator(spin=0.5, position=[0, 0, 0], alpha=[0, 1], beta=[1, 0], bath=bath,
                        r_bath=r_bath, r_dipole=r_dipole, order=order,
                        magnetic_field=[0, 0, B_tesla * T_TO_G], pulses=1, **kw)
    t = np.asarray(times_us, float)
    L = calc.compute(t * US_TO_MS, method="cce", quantity="coherence")
    L = np.asarray(L)
    T2, n = _fit(t, L)
    return EchoResult(t, L, T2, n, {"order": order, "r_bath": r_bath, "r_dipole": r_dipole,
                                     "B_T": B_tesla, "n_bath": len(bath), "pycce": "1.1.1"})


def hahn_echo_center(xyz_angstrom, isotopes, A_mhz, B_tesla, times_us, spin=1.0, zfs_ghz=None,
                     alpha=0, beta=1, order=2, r_bath=20.0, r_dipole=6.0,
                     secular: bool = False, Q_khz=None) -> EchoResult:
    """Hahn echo of a general central spin at the origin with explicit hyperfine tensors.

    A_mhz: (N, 3, 3) tensors for H = S . A . I with S the central spin.
    zfs_ghz: 3x3 ZFS tensor (H_zfs = S . D . S) in GHz, lab frame (B along z).
    alpha, beta: indices of central-spin eigenstates defining the qubit (0 = lowest).
    secular: keep only A_zz (lab frame).  Removes ESEEM (pseudo-secular terms) but keeps
             the hyperfine-field differences that drive pair flip-flop decoherence.
    """
    pc = import_pycce()
    A_mhz = np.asarray(A_mhz, float)
    if secular:
        As = np.zeros_like(A_mhz); As[:, 2, 2] = A_mhz[:, 2, 2]; A_mhz = As
    bath = make_bath(xyz_angstrom, isotopes, A_mhz, Q_khz)
    D = 0 if zfs_ghz is None else (np.asarray(zfs_ghz) * 1e6)[None]   # GHz -> kHz, shape (1, 3, 3)
    calc = pc.Simulator(spin=spin, position=[0, 0, 0], D=D, alpha=alpha, beta=beta, bath=bath,
                        r_bath=r_bath, r_dipole=r_dipole, order=order,
                        magnetic_field=[0, 0, B_tesla * T_TO_G], pulses=1)
    t = np.asarray(times_us, float)
    L = np.asarray(calc.compute(t * US_TO_MS, method="cce", quantity="coherence"))
    T2, n = _fit(t, L)
    return EchoResult(t, L, T2, n, {"order": order, "r_bath": r_bath, "r_dipole": r_dipole, "B_T": B_tesla,
                                     "n_bath": len(bath), "spin": spin, "alpha": alpha, "beta": beta, "secular": secular,
                                     "pycce": "1.1.1"})
