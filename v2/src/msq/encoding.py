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


def distinguishing_scale(model: TwoSpinModel, B_tesla: float) -> dict[str, float]:
    """Terms that distinguish spin 1 from spin 2 (GHz)."""
    g1 = np.mean(np.diag(_as_tensor(model.g1)))
    g2 = np.mean(np.diag(_as_tensor(model.g2)))
    dg = abs(g1 - g2) * units.MU_B * B_tesla / units.H_PLANCK * 1e-9
    A = max((np.max(np.abs(np.linalg.eigvalsh(_as_tensor(n.A_mhz)))) * 1e-3 for n in model.nuclei), default=0.0)
    return {"delta_g_zeeman": float(dg), "hyperfine_max": float(A)}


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
    X = max(distinguishing_scale(model, Bmag).values())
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
    enc = Encoding(name, float(ratio), float(X), rationale, qubit_lines, warnings)
    if enc.near_boundary:
        enc.warnings.append("ratio within 3x of an encoding boundary: encoding choice is uncertain.")
    return enc
