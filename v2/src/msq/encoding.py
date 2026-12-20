"""Explicit qubit encoding for a two-spin molecule.

Three encodings are recognised.  Which one applies is decided by comparing the
coupling between the two spins with what makes them distinguishable:

    C  = max(|2J|, |D|)                       exchange + dipolar coupling
    Xd = max(|Delta g| mu_B B / h,  A_max)    distinguishing terms (do not commute with S^2)

* C >= R_STRONG * Xd   -> "triplet"   : S is a good quantum number; the qubit is two
                                        sublevels of S = 1 on an allowed Delta M_S = +-1
                                        line, resolved by D.  (J < 0: triplet only
                                        thermally populated - flagged.  |2J| < |D|:
                                        singlet near-degenerate with the triplet - flagged.)
* C <= Xd / R_STRONG   -> "two_qubits": two weakly coupled S = 1/2 qubits, each addressed
                                        on its own line; J gives a CZ-type gate.
* otherwise            -> "S-T0"      : singlet and T0 mixed by Delta g / hyperfine.

R_STRONG = 10 is a heuristic separation-of-scales factor (stated, not tuned).
Near the boundaries the scorecard reports the encoding as uncertain.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import units
from .hamiltonian import OneSpinModel, TwoSpinModel, _as_tensor
from .spectrum import Transition, levels, transitions

R_STRONG = 10.0


@dataclass
class Encoding:
    name: str                  # "triplet" | "two_qubits" | "S-T0" | "single_spin"
    ratio: float               # C / Xd
    X_ghz: float               # Xd
    rationale: str
    qubit_lines: list[Transition]
    warnings: list[str]

    @property
    def near_boundary(self) -> bool:
        return (R_STRONG / 3 <= self.ratio <= 3 * R_STRONG) or (1 / (3 * R_STRONG) <= self.ratio <= 3 / R_STRONG)


def _g_eff(g, n: np.ndarray) -> np.ndarray:
    """Effective g along unit field direction(s) n (shape (3,) or (N, 3)): |g . n|."""
    return np.linalg.norm(np.atleast_2d(n) @ _as_tensor(g).T, axis=1)


def _sphere(n: int = 400) -> np.ndarray:
    """n quasi-uniform unit vectors (Fibonacci lattice); the field direction of a powder."""
    k = np.arange(n) + 0.5
    z = 1 - 2 * k / n
    phi = np.pi * (1 + 5 ** 0.5) * k
    r = np.sqrt(1 - z ** 2)
    return np.c_[r * np.cos(phi), r * np.sin(phi), z]


def delta_g_ghz(model: TwoSpinModel, B) -> np.ndarray:
    """|g1_eff - g2_eff| mu_B |B| / h (GHz) for field B (3-vector) or a list of field vectors."""
    B = np.atleast_2d(np.asarray(B, float))
    Bm = np.linalg.norm(B, axis=1)
    n = B / np.where(Bm > 0, Bm, 1)[:, None]
    return np.abs(_g_eff(model.g1, n) - _g_eff(model.g2, n)) * units.MU_B * Bm / units.H_PLANCK * 1e-9


def delta_g_powder(model: TwoSpinModel, B_tesla: float) -> dict[str, float]:
    """Spread of the Delta g Zeeman term over field orientations (frozen solution / powder), GHz."""
    d = delta_g_ghz(model, B_tesla * _sphere())
    return {"min": float(d.min()), "mean": float(d.mean()), "max": float(d.max())}


def distinguishing_scale(model: TwoSpinModel, B) -> dict[str, float]:
    """Terms that distinguish spin 1 from spin 2 (GHz) for field B (tesla: a 3-vector, or a magnitude
    taken along z).  The g term uses each spin's full g tensor along the field, so two identical but
    differently oriented centres (e.g. two tilted nitroxides) are distinguishable."""
    B = np.array([0, 0, float(B)]) if np.ndim(B) == 0 else np.asarray(B, float)
    dg = float(delta_g_ghz(model, B)[0])
    A = max((np.max(np.abs(np.linalg.eigvalsh(_as_tensor(n.A_mhz)))) * 1e-3 for n in model.nuclei), default=0.0)
    return {"delta_g_zeeman": dg, "hyperfine_max": float(A)}


def coupling_scale(model: TwoSpinModel) -> dict[str, float]:
    return {"exchange_2J": abs(2 * model.J_ghz), "zfs_D": abs(model.D_ghz)}


def choose_encoding(model: TwoSpinModel, B=(0, 0, 0.34), drive_direction=(1, 0, 0)) -> Encoding:
    if isinstance(model, OneSpinModel):
        lines = transitions(model, B, drive_direction)
        A = max((np.max(np.abs(np.linalg.eigvalsh(_as_tensor(n.A_mhz)))) * 1e-3 for n in model.nuclei), default=0.0)
        warnings = []
        if A > 0:
            warnings.append("hyperfine (A_max) splits the line: a hard pulse must exceed A_max, "
                            "or one hyperfine line is selected with a soft pulse")
        return Encoding("single_spin", float("inf"), float(A),
                        "one S = 1/2 electron spin: the qubit is m_S = -1/2 <-> +1/2 (electron Zeeman).",
                        lines, warnings)
    Bmag = float(np.linalg.norm(B))
    X = max(distinguishing_scale(model, B).values())
    C = max(coupling_scale(model).values())
    gap = abs(2 * model.J_ghz)
    ratio = float("inf") if X == 0 else C / X
    warnings: list[str] = []
    lines = transitions(model, B, drive_direction)
    lv = levels(model, B)

    if ratio >= R_STRONG:
        name = "triplet"
        trip_lines = [t for t in lines if lv[t.i].triplet_weight > 0.9 and lv[t.j].triplet_weight > 0.9]
        rationale = (f"coupling C = max(|2J|, |D|) = {C:.4g} GHz exceeds the distinguishing scale "
                     f"Xd = {X:.3g} GHz (Delta g Zeeman, hyperfine) by {ratio:.3g}x (>= {R_STRONG}): "
                     "S is a good quantum number; S<->T is magnetic-dipole forbidden, so the qubit "
                     "is a pair of triplet sublevels on an allowed Delta M_S = +-1 line, resolved by D.")
        if gap < abs(model.D_ghz):
            warnings.append("|2J| < |D|: singlet lies within the triplet's zero-field spread (spectator level).")
        if model.J_ghz < 0:
            warnings.append("J < 0: singlet ground state; triplet sublevels are only thermally populated "
                            f"(population ~ exp(-|2J|/kT)); requires kT >~ {gap:.3g} GHz.")
        if abs(model.D_ghz) == 0:
            warnings.append("D = 0: the two Delta M_S = +-1 lines coincide; a two-level qubit cannot be "
                            "selected spectroscopically (need D from DFT or the dipolar estimate).")
        qubit_lines = trip_lines
    elif ratio <= 1 / R_STRONG:
        name = "two_qubits"
        rationale = (f"C = {C:.3g} GHz is below Xd = {X:.3g} GHz by {X / max(C, 1e-300):.3g}x: the two spins are "
                     "individually addressable S = 1/2 qubits; J acts as a secular CZ-type coupling.")
        qubit_lines = lines
    else:
        name = "S-T0"
        rationale = (f"C = {C:.3g} GHz is comparable to Xd = {X:.3g} GHz (ratio {ratio:.3g}): "
                     "singlet and T0 mix; qubit = {|S>, |T0>} as in spin-correlated radical pairs.")
        qubit_lines = lines
    if not (np.allclose(_as_tensor(model.g1), _as_tensor(model.g2)) or Bmag == 0):
        pw = delta_g_powder(model, Bmag)
        A = distinguishing_scale(model, B)["hyperfine_max"]
        r_lo, r_hi = C / max(pw["max"], A, 1e-300), C / max(pw["min"], A, 1e-300)
        names = ["two_qubits" if r <= 1 / R_STRONG else "triplet" if r >= R_STRONG else "S-T0" for r in (r_lo, r_hi)]
        if len(set(names) | {name}) > 1:
            warnings.append(f"Δg depends on orientation ({pw['min'] * 1e3:.0f}–{pw['max'] * 1e3:.0f} MHz at {Bmag:g} T): "
                            f"in a frozen solution the encoding ranges over {', '.join(sorted(set(names) | {name}))}.")
    enc = Encoding(name, float(ratio), float(X), rationale, qubit_lines, warnings)
    if enc.near_boundary:
        enc.warnings.append("ratio within 3x of an encoding boundary: encoding choice is uncertain.")
    return enc
