"""Literature values with provenance.  Nothing here is invented.

All J values use H = -2J S1.S2 (as the source papers state, IJQC 2015 Eq. 1).
Uncertainty: the SI prints energies to 1e-5 Eh, so each J carries a rounding
floor of ~2.2 cm-1 (units.yamaguchi_rounding_uncertainty).  For the
6-311++G(d,p) values the energies are not printed; we assume the same floor
and say so in `note`.
"""
from __future__ import annotations

from .params import Parameter

IJQC = "Bhattacharya, Shil, Misra, Bytautas & Klein, IJQC 115, 1561 (2015), doi:10.1002/qua.24981"
PCCP = "Bhattacharya, Panda, Shil, Goswami & Misra, PCCP 14, 6905 (2012), doi:10.1039/c2cp00053a"
FLOOR = 2.2  # cm-1, from 1e-5 Eh energy printing

# diradical 1(c): (functional, basis, J cm-1, <S2>_T, <S2>_BS, where)
J_1C = [
    ("M05", "6-31G(d,p)", 2.20, 2.047, 1.048, f"{IJQC}, SI Table S1"),
    ("M05-2X", "6-31G(d,p)", 6.58, 2.045, None, f"{IJQC}, SI Table S2 (BS <S2> printed as 2.045: typo in SI)"),
    ("M06-L", "6-31G(d,p)", 6.59, 2.030, 1.031, f"{IJQC}, SI Table S3"),
    ("M06", "6-31G(d,p)", 13.16, 2.039, 1.038, f"{IJQC}, SI Table S4"),
    ("M06-2X", "6-31G(d,p)", 10.96, 2.038, 1.037, f"{IJQC}, SI Table S5"),
    ("M06-HF", "6-31G(d,p)", 2.20, 2.036, 1.036, f"{IJQC}, SI Table S6"),
    ("B3LYP", "6-31G(d,p)", 6.16, 2.037, 1.036, f"{IJQC}, SI Table S7 and main-text Table 5 (6.2)"),
    ("PBE0", "6-31G(d,p)", 13.14, 2.015, 1.013, f"{IJQC}, SI Table S8"),
    ("BP86", "6-31G(d,p)", 48.33, 2.015, 1.012, f"{IJQC}, SI Table S9"),
    ("M06", "6-311++G(d,p)", 13.1, 2.040, 1.038, f"{IJQC}, main-text Table 2"),
    ("B3LYP", "6-311++G(d,p)", 2.2, 2.038, 1.036, f"{IJQC}, main-text Table 2, quoting {PCCP}"),
]

# value used in the v1 internship report; its primary source is not yet identified
J_1C_V1_REPORT = Parameter(
    "J_v1", 2.81, "cm-1",
    source="Satsangi, MAHE internship report (Nov 2025); primary source NOT identified in IJQC 2015 or its SI",
    kind="literature", note="kept for comparison only; excluded from the scorecard until sourced")


def J_1c(functional: str, basis: str = "6-31G(d,p)") -> Parameter:
    for f, b, J, _, _, src in J_1C:
        if f == functional and b == basis:
            note = "rounding floor assumed (energies not printed)" if b != "6-31G(d,p)" else "rounding floor from 1e-5 Eh energies"
            return Parameter("J", J, "cm-1", source=src, kind="literature", unc=FLOOR, note=note)
    raise KeyError((functional, basis))


def J_1c_envelope(basis: str = "6-31G(d,p)", functionals=None) -> Parameter:
    """Interval spanning the chosen functionals' J(1c) +/- rounding floor."""
    rows = [r for r in J_1C if r[1] == basis and (functionals is None or r[0] in functionals)]
    lo = min(r[2] for r in rows) - FLOOR
    hi = max(r[2] for r in rows) + FLOOR
    names = ", ".join(r[0] for r in rows)
    central = sorted(r[2] for r in rows)[len(rows) // 2]
    return Parameter("J", central, "cm-1", source=f"{IJQC}: envelope over {names} ({basis})",
                     kind="literature", lo=lo, hi=hi,
                     note="central value = median of the functionals")


# ---------------------------------------------------------------------------
# Benchmarks with MEASURED values (checked against the source text, 15 Dec 2026)
BROOK1996 = ("Brook, Fox, Lynch & Fox, J. Phys. Chem. 100, 2066 (1996), doi:10.1021/jp951573e")
CANARIE2020 = ("Canarie, Jahn & Stoll, J. Phys. Chem. Lett. 11, 3396 (2020), doi:10.1021/acs.jpclett.0c00768")
JAHN2022 = ("Jahn, Canarie & Stoll, J. Phys. Chem. Lett. 13, 5474 (2022), doi:10.1021/acs.jpclett.2c00939")

BENCHMARKS = {
    # 1,1',5,5'-tetramethyl-6,6'-dioxo-3,3'-biverdazyl, C8H12N8O2 (30 atoms)
    "biverdazyl_J": Parameter(
        "J", -380.0, "cm-1", kind="literature",
        source=f"{BROOK1996}, abstract/p. 2067/Fig. 6: triplet 760 cm-1 above singlet ground state "
               "(frozen CHCl3, X-band half-field EPR intensity vs T); converted to H = -2J S1.S2 by us",
        note="paper reports the S-T gap (760 cm-1), not a Hamiltonian J; molecule probably twisted in "
             "solution while the X-ray structure is planar - DFT J is dihedral-sensitive"),
    "biverdazyl_D": Parameter("D", 0.038, "cm-1", kind="literature",
                              source=f"{BROOK1996}, abstract (|D|, frozen CHCl3)"),
    "biverdazyl_E": Parameter("E", 0.0016, "cm-1", kind="literature",
                              source=f"{BROOK1996}, abstract (frozen CHCl3)"),
    # Hahn-echo phase-memory times, 1:1 (w:w) H2O:glycerol, 20 K, ~33 GHz; fit exp[-(2tau/TM)^x]
    "TEMPO_TM": Parameter("T2", 4.33, "us", kind="literature",
                          source=f"{CANARIE2020}, Fig. 3 caption (200 uM, x = 2.77)"),
    "d18TEMPO_TM": Parameter("T2", 4.23, "us", kind="literature",
                             source=f"{CANARIE2020}, Fig. 3 caption (100 uM, x = 2.81)"),
    "p1TAM_TM": Parameter("T2", 5.37, "us", kind="literature",
                          source=f"{CANARIE2020}, Fig. 3 caption (perdeuterated trityl, ~10 uM, x = 3.37)"),
    # d18-TEMPO in partially deuterated 1:1 water:glycerol, 20 K, 1.2 T: TM = TM_1M * ([1H]/M)^-p
    "d18TEMPO_TM_1M": Parameter("TM_1M", 93.0, "us", kind="literature", unc=10.0,
                                source=f"{JAHN2022}, Fig. 3 caption"),
    "d18TEMPO_TM_p": Parameter("p", 0.65, "", kind="literature", unc=0.05,
                               source=f"{JAHN2022}, Fig. 3 caption"),
    "glycerol_water_protons": Parameter("[1H]", 111.4, "M", kind="literature",
                                        source=f"{JAHN2022}, p. 5475 (natural-abundance 1:1 water:glycerol)"),
}
