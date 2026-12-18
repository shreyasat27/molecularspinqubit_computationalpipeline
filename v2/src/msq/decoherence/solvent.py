"""Random solvent-proton baths for CCE (glassy frozen solution, no MD).

The proton number density follows from the molar proton concentration:
n = c [mol/L] * N_A / 1e27 per cubic angstrom.  Protons are placed uniformly in a
spherical shell r_min <= r <= r_max around the electron; r_min models the volume
excluded by the radical itself.  This is cruder than MD solvation shells.
"""
from __future__ import annotations

import numpy as np

from .. import units

PROTONS_GLYCEROL_WATER_M = 111.4   # Jahn, Canarie & Stoll 2022, p. 5475


def number_density(c_molar: float) -> float:
    return c_molar * units.N_A / 1e27


def random_shell(c_molar: float, r_min: float, r_max: float, seed: int = 0) -> np.ndarray:
    rng = np.random.default_rng(seed)
    vol = 4 / 3 * np.pi * (r_max**3 - r_min**3)
    n = rng.poisson(number_density(c_molar) * vol)
    u = rng.random(n)
    r = (r_min**3 + u * (r_max**3 - r_min**3)) ** (1 / 3)
    v = rng.normal(size=(n, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    return v * r[:, None]
