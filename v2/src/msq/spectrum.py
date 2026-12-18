"""Energy levels, allowed microwave transitions, Boltzmann populations."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import units
from .hamiltonian import TwoSpinModel


@dataclass
class Level:
    index: int
    energy_ghz: float
    triplet_weight: float      # <P_T>, 1 = pure triplet, 0 = pure singlet
    ms: float                  # <Sz_total>


@dataclass
class Transition:
    i: int                     # lower level
    j: int                     # upper level
    freq_ghz: float
    matrix_element: float      # |<j| V |i>| with V the drive operator, in GHz per tesla of B1
    rel_intensity: float       # |V_ij|^2 normalised to a free S=1/2 (g_e/2 * mu_B/h)^2
    population_diff: float | None = None

    def rabi_ghz(self, B1_tesla: float) -> float:
        """Rabi frequency (cycles/ns) for a linearly polarised B1 in the rotating-wave
        approximation: Omega/2pi = |V_ij| * B1 (half of the linear amplitude is co-rotating;
        V already uses S=sigma/2, so for a free spin |V_ij| = g mu_B/(2h))."""
        return self.matrix_element * B1_tesla


def levels(model: TwoSpinModel, B=(0, 0, 0)) -> list[Level]:
    w, v = model.eig(B)
    PT = model.projector_triplet()
    Sz = model.S[2]
    out = []
    for k in range(len(w)):
        psi = v[:, k]
        out.append(Level(k, float(w[k]), float(np.real(psi.conj() @ PT @ psi)),
                         float(np.real(psi.conj() @ Sz @ psi))))
    return out


def levels_vs_field(model: TwoSpinModel, B_values_T, direction=(0, 0, 1)) -> np.ndarray:
    """Array (nB, dim) of eigenvalues in GHz, field along `direction`."""
    n = np.asarray(direction, float)
    n = n / np.linalg.norm(n)
    H0 = model.H0()
    Hz1 = model.H_zeeman(n)           # Zeeman is linear in B
    return np.array([np.linalg.eigvalsh(H0 + b * Hz1) for b in np.atleast_1d(B_values_T)])


def boltzmann(energies_ghz, T_kelvin: float) -> np.ndarray:
    E = np.asarray(energies_ghz, float)
    if T_kelvin <= 0:
        p = np.zeros_like(E)
        p[np.argmin(E)] = 1.0
        return p
    x = -(E - E.min()) / units.thermal_energy(T_kelvin, "GHz")
    p = np.exp(x)
    return p / p.sum()


def transitions(model: TwoSpinModel, B=(0, 0, 0), drive_direction=(1, 0, 0),
                T_kelvin: float | None = None, min_rel_intensity: float = 1e-4) -> list[Transition]:
    """Allowed magnetic-dipole transitions, sorted by frequency.

    `min_rel_intensity` is relative to a free electron (|V|^2 = (g_e mu_B / 2h)^2).
    A singlet <-> triplet line therefore appears only when Delta g or hyperfine
    mixing gives it intensity.
    """
    w, v = model.eig(B)
    V = v.conj().T @ model.drive_operator(drive_direction) @ v
    ref = (units.G_E * units.MU_B / (2 * units.H_PLANCK) * 1e-9) ** 2
    pops = boltzmann(w, T_kelvin) if T_kelvin is not None else None
    out = []
    for i in range(len(w)):
        for j in range(i + 1, len(w)):
            m = abs(V[j, i])
            rel = m**2 / ref
            if rel >= min_rel_intensity and w[j] - w[i] > 0:
                out.append(Transition(i, j, float(w[j] - w[i]), float(m), float(rel),
                                      None if pops is None else float(pops[i] - pops[j])))
    return sorted(out, key=lambda t: t.freq_ghz)


def st_mixing_intensity(model: TwoSpinModel, B=(0, 0, 0), drive_direction=(1, 0, 0)) -> float:
    """Largest relative intensity of any line whose levels differ in singlet character by > 0.5."""
    lv = levels(model, B)
    best = 0.0
    for t in transitions(model, B, drive_direction, min_rel_intensity=0.0):
        if abs(lv[t.i].triplet_weight - lv[t.j].triplet_weight) > 0.5:
            best = max(best, t.rel_intensity)
    return best
