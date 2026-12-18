"""Units and conventions.

Convention used everywhere in this package (same as Shil's group and
Bhattacharya et al., IJQC 115, 1561 (2015), Eqs. 1-3):

    H_ex = -2 J S1.S2        =>   E(T) - E(S) = -2J,   gap  E(S) - E(T) = 2J

so J > 0 is ferromagnetic (triplet ground state) and J < 0 antiferromagnetic.

Internal energy unit: GHz (energy / h).  Every function that accepts an
energy takes an explicit unit string.

Constants: CODATA 2018 exact / recommended values.
"""
from __future__ import annotations

import math

# --- CODATA 2018 -----------------------------------------------------------
H_PLANCK = 6.62607015e-34          # J s (exact)
C_LIGHT = 299_792_458.0            # m / s (exact)
K_B = 1.380649e-23                 # J / K (exact)
E_CHARGE = 1.602176634e-19         # C (exact)
MU_B = 9.2740100783e-24            # J / T
MU_N = 5.0507837461e-27            # J / T
G_E = 2.00231930436256             # free-electron g (magnitude)
E_H = 4.3597447222071e-18          # J (Hartree)
N_A = 6.02214076e23                # 1/mol (exact)
MU0_OVER_4PI = 1.00000000055e-7    # T^2 m^3 / J  (mu0 / 4pi)

# Energy of 1 <unit> in joules
_TO_JOULE = {
    "J": 1.0,
    "Hz": H_PLANCK,
    "kHz": 1e3 * H_PLANCK,
    "MHz": 1e6 * H_PLANCK,
    "GHz": 1e9 * H_PLANCK,
    "THz": 1e12 * H_PLANCK,
    "cm-1": H_PLANCK * C_LIGHT * 100.0,
    "eV": E_CHARGE,
    "meV": 1e-3 * E_CHARGE,
    "K": K_B,
    "Eh": E_H,
    "kcal/mol": 4184.0 / 6.02214076e23,
    "kJ/mol": 1000.0 / 6.02214076e23,
}

ENERGY_UNITS = tuple(_TO_JOULE)


def convert(value, unit_from: str, unit_to: str):
    """Convert an energy (or energy-equivalent frequency/temperature/wavenumber).

    Works on floats and numpy arrays.
    >>> round(convert(1.0, "cm-1", "GHz"), 6)
    29.979246
    """
    try:
        return value * (_TO_JOULE[unit_from] / _TO_JOULE[unit_to])
    except KeyError as err:
        raise ValueError(f"unknown energy unit {err.args[0]!r}; known: {ENERGY_UNITS}") from None


def to_ghz(value, unit: str):
    return convert(value, unit, "GHz")


# --- exchange-convention helpers -------------------------------------------
# Supported Hamiltonian conventions for a two-spin exchange constant:
#   "-2J"  : H = -2 J S1.S2   (this package; Yamaguchi/Noodleman literature)
#   "-J"   : H = -J  S1.S2
#   "+J"   : H = +J  S1.S2    (common in physics / EPR literature)
#   "+2J"  : H = +2J S1.S2
_COEF = {"-2J": -2.0, "-J": -1.0, "+J": 1.0, "+2J": 2.0}


def convert_exchange(value, conv_from: str, conv_to: str = "-2J"):
    """Re-express an exchange constant in another Hamiltonian convention.

    The physical coupling c (H = c S1.S2) is preserved: c = k_from * J_from.
    """
    return value * _COEF[conv_from] / _COEF[conv_to]


def st_gap(J, unit: str = "cm-1", unit_to: str | None = None):
    """Singlet-triplet gap E(S) - E(T) = 2J (convention H = -2J S1.S2).

    Positive gap => triplet below singlet (ferromagnetic).
    """
    gap = 2.0 * J
    return gap if unit_to is None else convert(gap, unit, unit_to)


def J_from_gap(gap, unit: str = "cm-1", unit_to: str | None = None):
    """Inverse of st_gap."""
    J = 0.5 * gap
    return J if unit_to is None else convert(J, unit, unit_to)


def yamaguchi_J(E_bs, E_hs, s2_hs, s2_bs, unit_in: str = "Eh", unit_out: str = "cm-1"):
    """Yamaguchi formula for H = -2J S1.S2 (IJQC 2015 Eq. 3):

        J = (E_BS - E_HS) / (<S^2>_HS - <S^2>_BS)
    """
    denom = s2_hs - s2_bs
    if denom <= 0:
        raise ValueError(f"<S^2>_HS - <S^2>_BS must be > 0 (got {denom})")
    return convert((E_bs - E_hs) / denom, unit_in, unit_out)


def yamaguchi_rounding_uncertainty(energy_resolution: float, s2_hs, s2_bs,
                                   unit_in: str = "Eh", unit_out: str = "cm-1"):
    """Worst-case |dJ| if both energies are only known to +/- resolution/2.

    For energies printed to 1e-5 Eh this is ~2.2 cm-1, the floor that
    affects the literature J values of diradical 1(c).
    """
    return convert(energy_resolution / (s2_hs - s2_bs), unit_in, unit_out)


# --- magnetic helpers -------------------------------------------------------
def zeeman_ghz(g: float, B_tesla: float) -> float:
    """g mu_B B / h in GHz (splitting of an S = 1/2 doublet)."""
    return g * MU_B * B_tesla / H_PLANCK * 1e-9


def resonance_field(freq_ghz: float, g: float = G_E) -> float:
    """Field (T) at which an S=1/2 with factor g resonates at freq_ghz."""
    return freq_ghz * 1e9 * H_PLANCK / (g * MU_B)


def dipolar_constant_mhz(r_nm: float, g1: float = G_E, g2: float = G_E) -> float:
    """Point-dipole coupling d = (mu0/4pi) g1 g2 mu_B^2 / (h r^3), in MHz.

    About 52.04 MHz at r = 1 nm for two free electrons.
    The coupling tensor is S1.T.S2 with T = d (1 - 3 r r^T).
    """
    r = r_nm * 1e-9
    return MU0_OVER_4PI * g1 * g2 * MU_B**2 / (H_PLANCK * r**3) * 1e-6


def thermal_energy(T_kelvin: float, unit: str = "GHz") -> float:
    """k_B T in the requested unit."""
    return convert(T_kelvin, "K", unit)


def ghz_per_kelvin() -> float:
    return convert(1.0, "K", "GHz")


__all__ = [n for n in dir() if not n.startswith("_") and n not in {"annotations", "math"}]
