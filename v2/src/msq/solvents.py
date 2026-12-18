"""Glass-forming EPR solvents: nuclear-spin concentrations for the T2 bath.

Concentration of solvent 1H (or 2H) in mol/L:  c = n_H * rho / M * 1000.
Densities are room-temperature values (sources per entry); a frozen glass is a few
per cent denser, so the bath is slightly too dilute and T2 slightly too long.  That
bias is small next to the CCE benchmark error (T2/CCE2-random-solvent) and is stated
in the report.  Solvent nuclei other than H (e.g. 35Cl in CH2Cl2: small, quadrupolar)
are not included in the bath.
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Solvent:
    key: str
    name: str
    n_H: int | None          # H atoms per molecule (None: concentration given directly)
    M: float | None          # g/mol
    rho: float | None        # g/cm3
    source: str
    c_H: float | None = None  # mol/L, when given directly (mixtures)
    note: str = ""

    @property
    def proton_molar(self) -> float:
        if self.c_H is not None:
            return self.c_H
        return self.n_H * self.rho / self.M * 1000.0


SOLVENTS = {s.key: s for s in [
    Solvent("water_glycerol", "water:glycerol 1:1 (w/w)", None, None, None,
            "1H concentration 111.4 M from Jahn, Canarie & Stoll, J. Phys. Chem. Lett. 13, 5474 (2022), p. 5475",
            c_H=111.4),
    Solvent("water_glycerol_80_20", "water:glycerol 80:20 (v/v)", None, None, None,
            "computed: 0.8 x 0.9950/18.015 x 2 + 0.2 x 1.2613/92.094 x 8 mol H per mL (water 0.9950 g/cm3 at 25 C, "
            "Merck Index; glycerol 1.2613 g/cm3 at 20 C, CRC; via PubChem CIDs 962, 753); volume contraction ignored",
            c_H=(0.8 * 0.9950 / 18.015 * 2 + 0.2 * 1.2613 / 92.094 * 8) * 1000.0),
    Solvent("toluene", "toluene", 8, 92.14, 0.8623,
            "density 0.8623 g/cm3 at 20 C, CRC Handbook (via PubChem CID 1140, read 17 Dec 2026)"),
    Solvent("ethanol", "ethanol", 6, 46.07, 0.7893,
            "density 0.7893 g/cm3 at 20 C, CRC Handbook (via PubChem CID 702, read 17 Dec 2026)"),
    Solvent("2-MeTHF", "2-methyltetrahydrofuran", 10, 86.13, 0.853,
            "density 0.853 g/cm3 at 20 C (PubChem CID 7301, read 17 Dec 2026; primary source not given)"),
    Solvent("THF", "tetrahydrofuran", 8, 72.11, 0.8833,
            "density 0.8833 g/cm3 at 25 C, CRC Handbook (via PubChem CID 8028, read 17 Dec 2026)",
            note="THF alone tends to crystallise; usually used in mixtures"),
    Solvent("o-terphenyl", "o-terphenyl", 14, 230.31, 1.1,
            "density 1.1 g/cm3 (PubChem CID 6766, NIOSH; read 17 Dec 2026)"),
    Solvent("DCM", "dichloromethane", 2, 84.93, 1.3266,
            "density 1.3266 g/cm3 at 20 C (PubChem CID 6344, read 17 Dec 2026)",
            note="35/37Cl nuclei not in the bath; CH2Cl2 alone tends to crystallise"),
]}

ALIASES = {"H": ("water_glycerol", 1.0), "D": ("water_glycerol", 0.0), "none": (None, 1.0)}


def parse(spec: str) -> tuple[str | None, float]:
    """Solvent spec -> (solvent key or None, fraction of exchangeable H sites that are 1H; the rest 2H).

    'H' | 'D' | 'none' | '<key>' | '<key>-d' (fully deuterated) | '<key>@f' (f = 1H fraction, 0..1),
    e.g. 'water_glycerol@0.25' for a 25 % protonated / 75 % deuterated glass."""
    if spec in ALIASES:
        return ALIASES[spec]
    if "@" in spec:
        key, f = spec.split("@", 1)
        f = float(f)
        if not 0.0 <= f <= 1.0:
            raise ValueError(f"protonated fraction must be in [0, 1], got {f}")
    elif spec.endswith("-d"):
        key, f = spec[:-2], 0.0
    else:
        key, f = spec, 1.0
    if key not in SOLVENTS:
        raise ValueError(f"unknown solvent '{spec}'; choose from {sorted(SOLVENTS)} (append -d for deuterated "
                         "or @f for a 1H fraction f), or H / D / none")
    return key, f


def proton_conc(spec: str) -> float:
    """1H concentration (mol/L) of the solvent spec; 0 for 'none'."""
    key, f = parse(spec)
    return 0.0 if key is None else SOLVENTS[key].proton_molar * f


def describe(spec: str) -> str:
    key, f = parse(spec)
    if key is None:
        return "no solvent nuclei"
    s = SOLVENTS[key]
    c = s.proton_molar
    if f == 1.0:
        return f"{s.name} ({c:.1f} M 1H)"
    if f == 0.0:
        return f"deuterated {s.name} ({c:.1f} M 2H)"
    return f"{s.name}, {100 * f:.0f} % protonated ({c * f:.1f} M 1H + {c * (1 - f):.1f} M 2H)"
