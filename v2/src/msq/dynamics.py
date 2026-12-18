"""Driven qubit dynamics with a QuTiP Lindblad model.

Time in ns, frequencies in GHz (cycles/ns); QuTiP Hamiltonians are 2*pi*f.

T1 and T2 are *inputs* and must come with a source (PyCCE T2, a toy T1, or
literature).  This module does not predict them.

Two-level model (rotating frame, RWA):
    H/2pi = (Delta/2)(|e><e| - |g><g|) + (Omega/2)(|g><e| + |e><g|)
    L1 = sqrt(1/T1) |g><e|                  (T = 0 relaxation)
    Lphi = sqrt(gamma_phi / 2) sigma_z,  gamma_phi = 1/T2 - 1/(2 T1)
"""
from __future__ import annotations

import numpy as np
import qutip

TWO_PI = 2 * np.pi


def _ops():
    g, e = qutip.basis(2, 0), qutip.basis(2, 1)
    return g, e, g * e.dag(), e * e.dag() - g * g.dag()


def collapse_ops(T1_ns: float | None, T2_ns: float | None) -> list:
    g, e, sm, sz = _ops()
    c = []
    if T1_ns and np.isfinite(T1_ns):
        c.append(np.sqrt(1.0 / T1_ns) * sm)
    if T2_ns and np.isfinite(T2_ns):
        gphi = 1.0 / T2_ns - (0.5 / T1_ns if T1_ns and np.isfinite(T1_ns) else 0.0)
        if gphi < -1e-12:
            raise ValueError("T2 > 2 T1 is unphysical")
        if gphi > 0:
            c.append(np.sqrt(gphi / 2.0) * sz)
    return c


def H_rotating(f_rabi_ghz: float, detuning_ghz: float = 0.0):
    g, e, sm, sz = _ops()
    return TWO_PI * (0.5 * detuning_ghz * sz + 0.5 * f_rabi_ghz * (sm + sm.dag()))


def rabi(f_rabi_ghz: float, t_ns, T1_ns=None, T2_ns=None, detuning_ghz: float = 0.0) -> np.ndarray:
    """Excited-state population vs time, starting in |g>."""
    g, e, sm, sz = _ops()
    res = qutip.mesolve(H_rotating(f_rabi_ghz, detuning_ghz), g * g.dag(), np.asarray(t_ns, float),
                        collapse_ops(T1_ns, T2_ns), e_ops=[e * e.dag()])
    return np.asarray(res.expect[0])


def average_gate_fidelity(S, U) -> float:
    """F_avg of a superoperator S (or unitary) w.r.t. target unitary U."""
    d = U.shape[0]
    S = S if S.issuper else qutip.to_super(S)
    F_pro = (qutip.to_super(U).dag() * S).tr().real / d**2
    return (d * F_pro + 1) / (d + 1)


def pi_pulse(f_rabi_ghz: float, T1_ns=None, T2_ns=None, detuning_ghz: float = 0.0) -> dict:
    """Square pi pulse (X gate up to a global phase); returns duration and F_avg."""
    t_pi = 0.5 / f_rabi_ghz
    H = H_rotating(f_rabi_ghz, detuning_ghz)
    c = collapse_ops(T1_ns, T2_ns)
    # time-independent generator: exact exponential instead of ODE integration
    S = (qutip.liouvillian(H, c) * t_pi).expm()
    U_target = (-1j * np.pi / 2 * qutip.sigmax()).expm()
    return {"t_pi_ns": t_pi, "F_avg": average_gate_fidelity(S, U_target)}


def cz_time_ns(J_ghz: float) -> float:
    """Gate time for a CZ-equivalent from secular exchange -2J Sz1 Sz2 = -(J/2) sz sz.

    exp(i pi J t sz sz) equals exp(i pi/4 sz sz) (CZ up to local Z) at t = 1/(4|J|).
    Valid only in the weak-coupling ("two_qubits") encoding.
    """
    return 1.0 / (4.0 * abs(J_ghz))


def lab_frame_populations(H0_ghz: np.ndarray, V_ghz_per_T: np.ndarray, B1_T: float, f_drive_ghz: float,
                          rho0: np.ndarray, t_ns, dims=None) -> np.ndarray:
    """Full multilevel lab-frame evolution under H0 + B1 cos(2 pi f t) V (no dissipation).

    Returns populations (nt, dim) in the eigenbasis of H0.  Used to check leakage
    out of the encoded subspace; expensive for GHz drives over us timescales.
    """
    w, v = np.linalg.eigh(H0_ghz)
    dims = dims or [[H0_ghz.shape[0]], [H0_ghz.shape[0]]]
    H0e = qutip.Qobj(np.diag(w), dims=dims)
    Ve = qutip.Qobj(v.conj().T @ V_ghz_per_T @ v, dims=dims)
    rho = qutip.Qobj(v.conj().T @ rho0 @ v, dims=dims)
    H = [TWO_PI * H0e, [TWO_PI * B1_T * Ve, lambda t, args: np.cos(TWO_PI * f_drive_ghz * t)]]
    projs = [qutip.Qobj(np.diag(np.eye(len(w))[k]), dims=dims) for k in range(len(w))]
    res = qutip.mesolve(H, rho, np.asarray(t_ns, float), [], e_ops=projs,
                        options={"nsteps": 10**7, "max_step": 0.05 / max(f_drive_ghz, 1e-9)})
    return np.array(res.expect).T
