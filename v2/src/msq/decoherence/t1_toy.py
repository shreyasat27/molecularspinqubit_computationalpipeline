"""TOY MODEL of spin-lattice relaxation.  NOT a prediction of T1.

What this is
------------
The textbook phenomenological rate law

    1/T1 = A_dir * B^m * T  +  A_ram * T^n  +  A_orb / (exp(Delta / k T) - 1)

(direct one-phonon, Raman two-phonon, Orbach via a real excited state Delta).
The prefactors are *free parameters*: nothing in this package computes them.
The module is used only to (i) scan T1 over orders of magnitude and show where
T1 would start to limit T2 and gate fidelity, and (ii) state the temperature
scaling one would test experimentally.

What it is not
--------------
A first-principles T1 requires spin-phonon coupling coefficients dH_spin/dQ for
the lattice phonons of the crystal (or glass) and an open-quantum-system
treatment (Redfield / time-convolutionless master equation), as in
  * A. Lunghi, Sci. Adv. 8, eabn7880 (2022), doi:10.1126/sciadv.abn7880
  * R. Nabi et al., J. Am. Chem. Soc. (2023), doi:10.1021/jacs.3c06015
  * S. Mondal & A. Lunghi, J. Am. Chem. Soc. 144, 22965 (2022)
Limitations of any gas-phase shortcut: no acoustic / lattice phonons, no
intermolecular modes, harmonic only, and the Redfield regime (weak coupling,
Markovian bath) must be checked.
"""
from __future__ import annotations

import numpy as np

from .. import units

LABEL = "TOY MODEL (free prefactors; not a T1 prediction)"


def rate(T_kelvin, B_tesla=0.34, A_dir=0.0, m=4, A_ram=0.0, n=9, A_orb=0.0, Delta_K=None):
    """1/T1 in 1/s for the phenomenological law; all prefactors are user inputs."""
    T = np.asarray(T_kelvin, float)
    r = A_dir * B_tesla**m * T + A_ram * T**n
    if A_orb and Delta_K:
        r = r + A_orb / np.expm1(Delta_K / T)
    return r


def t1_limit_on_t2(T1_s):
    """T1 caps T2 at 2*T1."""
    return 2.0 * np.asarray(T1_s, float)


def required_T1(T2_target_s: float, margin: float = 10.0) -> float:
    """T1 needed so relaxation is a minor (1/margin) part of the T2 budget: 1/(2T1) <= 1/(margin T2)."""
    return margin * T2_target_s / 2.0


def orbach_gap_singlet(J_cm: float) -> float:
    """For a ferromagnetic diradical the singlet at 2J is the nearest real excited state;
    an Orbach-like process through it has Delta = 2J (in kelvin)."""
    return units.st_gap(J_cm, "cm-1", "K")
