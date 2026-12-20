"""What a molecule needs, what this pipeline can compute for it, and how well.

`profile()` reads a structure (and, once a DFT spin density exists, the spin
populations) and `assess()` returns one `Check` per observable of the scorecard:

    status  "computed"     - method benchmarked for this class of molecule
            "n/a"          - not needed for this class (e.g. J for one spin)
            "approximate"  - computed, but outside the benchmarked range: wider error, stated
            "not_computed" - cannot be computed with the local resources; the upgrade path
                             says what would be needed; the scorecard marks it uncertain

The rules encode what a radical spin qubit needs (DiVincenzo observables mapped to
spin-Hamiltonian terms), so the same report tells the user which features matter
for a new molecule even when the pipeline cannot compute them.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import accuracy

LIGHT = {"H", "B", "C", "N", "O", "F"}                       # Koseki Z <= 10, benchmarked
SECOND_ROW = {"Si", "P", "S", "Cl"}                          # Koseki charges exist, not benchmarked
TRANSITION = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg".split())
LANTHANIDE = set("La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu".split())

# Cost model: wall time of one single-threaded UKS SCF on this Mac, t ~ k * nbf^3,
# fitted to TEMPO (240 bf, 241 s, no DF) and 1(c) (685 bf, ~4000 s per state, DF).
SCF_SECONDS_PER_NBF3 = 1.5e-5
# Cartesian 6-31G(d,p) functions per atom
NBF_631GDP = {"H": 5, "He": 5, **{e: 15 for e in ("Li", "Be", "B", "C", "N", "O", "F", "Ne")},
              **{e: 19 for e in ("Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar")}}


@dataclass
class Profile:
    symbols: list[str]
    xyz: np.ndarray                      # Angstrom
    multiplicity: int
    charge: int = 0
    spin_pop: np.ndarray | None = None   # Mulliken spin per atom (from DFT), optional
    sites: list[list[int]] | None = None  # atom indices of each radical centre, optional

    @property
    def elements(self) -> set[str]:
        return set(self.symbols)

    @property
    def n_atoms(self) -> int:
        return len(self.symbols)

    @property
    def n_unpaired(self) -> int:
        return self.multiplicity - 1

    @property
    def nbf(self) -> int | None:
        try:
            return int(sum(NBF_631GDP[s] for s in self.symbols))
        except KeyError:
            return None

    def scf_hours(self) -> float | None:
        return None if self.nbf is None else SCF_SECONDS_PER_NBF3 * self.nbf**3 / 3600

    def methyl_groups(self) -> int:
        """Carbons bonded (< 1.2 A) to exactly three hydrogens."""
        X = self.xyz
        n = 0
        for i, s in enumerate(self.symbols):
            if s != "C":
                continue
            d = np.linalg.norm(X - X[i], axis=1)
            if sum(1 for j, t in enumerate(self.symbols) if t == "H" and d[j] < 1.2) == 3:
                n += 1
        return n

    def centres(self) -> list[list[int]]:
        """Radical centres: given `sites`, else clusters of atoms with |spin| > 0.1 (bonded, < 1.8 A)."""
        if self.sites:
            return self.sites
        if self.spin_pop is None:
            return []
        idx = [i for i in range(self.n_atoms) if abs(self.spin_pop[i]) > 0.1]
        groups: list[list[int]] = []
        for i in idx:
            near = [g for g in groups if any(np.linalg.norm(self.xyz[i] - self.xyz[j]) < 1.8 for j in g)]
            merged = [i] + [j for g in near for j in g]
            groups = [g for g in groups if g not in near] + [sorted(merged)]
        return groups

    def centre_separation(self) -> float | None:
        c = self.centres()
        if len(c) != 2:
            return None
        w = np.abs(self.spin_pop) if self.spin_pop is not None else np.ones(self.n_atoms)
        p = [np.average(self.xyz[g], axis=0, weights=w[g]) for g in c]
        return float(np.linalg.norm(p[0] - p[1]))


@dataclass
class Check:
    observable: str
    needed_for: str
    status: str
    method: str
    accuracy_key: str | None
    notes: list[str] = field(default_factory=list)
    upgrade: str = ""
    measure: str = ""          # what an experimentalist can measure to confirm or replace it

    def row(self) -> str:
        return (f"| {self.observable} | {self.needed_for} | **{self.status}** | {self.method} | "
                f"{'; '.join(self.notes) or '—'} | {self.upgrade or '—'} |")


def kind(p: Profile) -> str:
    """'monoradical' | 'biradical' | 'polyradical' | 'closed_shell' | 'metal' | 'lanthanide'"""
    if p.elements & LANTHANIDE:
        return "lanthanide"
    if p.elements & TRANSITION:
        return "metal"
    return {0: "closed_shell", 1: "monoradical", 2: "biradical"}.get(p.n_unpaired, "polyradical")


def assess(p: Profile) -> dict:
    k = kind(p)
    heavy_main = p.elements - LIGHT - SECOND_ROW - TRANSITION - LANTHANIDE
    checks: list[Check] = []
    blockers: list[str] = []

    if k in ("metal", "lanthanide"):
        blockers.append(f"{k} centre: g, D and hyperfine are dominated by spin-orbit coupling and need "
                        "multireference methods (CASSCF/NEVPT2, e.g. ORCA). Not computed here; supply them "
                        "as literature parameters and the scorecard and T2 steps still run.")
    if k == "closed_shell":
        blockers.append("closed-shell molecule: no electron spin qubit")
    if k == "polyradical":
        blockers.append(f"{p.n_unpaired} unpaired electrons: the spin model handles one or two S=1/2 centres; "
                        "more need a multi-site Heisenberg fit from several broken-symmetry states")
    if heavy_main:
        blockers.append(f"heavy main-group atoms {sorted(heavy_main)}: spin-orbit too large for the "
                        "Koseki g and point-dipole D; treat g and D as approximate at best")

    hours = p.scf_hours()
    cost = f"~{hours:.1g} h per SCF on this Mac" if hours else "cost unknown (basis not tabulated)"
    if hours and hours > 24:
        blockers.append(f"{p.nbf} basis functions: {cost}; use a smaller basis or a truncated model")

    light = p.elements <= LIGHT
    second = bool(p.elements & SECOND_ROW)

    # --- exchange J ------------------------------------------------------------
    if k == "biradical":
        c = Check("exchange J", "encoding; S-T gap; 2-qubit gate", "computed", "BS-DFT B3LYP, Yamaguchi",
                  "J/BS-B3LYP", upgrade=accuracy.get("J/BS-B3LYP").upgrade,
                  measure="half-field (Δm_s = 2) EPR intensity vs temperature, or SQUID χT vs T (Bleaney–Bowers fit); "
                          "fluid-solution EPR line pattern when |J| is comparable to the hyperfine")
        sep = p.centre_separation()
        if sep is not None and sep < 4.0:
            c.status = "approximate"
            c.notes.append(f"centres only {sep:.1f} A apart: strong coupling, check <S2>_BS")
        checks.append(c)
    elif k == "monoradical":
        checks.append(Check("exchange J", "—", "n/a", "one spin: no exchange", None))

    # --- g -----------------------------------------------------------------------
    if k in ("monoradical", "biradical"):
        st = "computed" if light else "approximate"
        c = Check("g tensor", "qubit frequency; Δg addressability", st, "UKS B3LYP, Koseki SOC, CPKS",
                  "g/Koseki-B3LYP", upgrade=accuracy.get("g/Koseki-B3LYP").upgrade,
                  measure="frozen-solution cw EPR at X and Q band, simulated (e.g. EasySpin); high-field EPR for small Δg")
        if second:
            c.notes.append("second-row atoms: Koseki charges untested here; error bar doubled")
        if k == "biradical":
            c.notes.append("one g tensor for the whole triplet, so Δg between the two centres is taken as 0; two "
                           "tilted but identical centres do differ in g along the field (the encoding check handles "
                           "this when each centre's tensor is given). Site g: compute each half with the other "
                           "radical reduced (e.g. N–O• → N–OH), or measure by multifrequency EPR")
        checks.append(c)
    else:
        checks.append(Check("g tensor", "qubit frequency", "not_computed", "—", None,
                            upgrade=accuracy.get("g/Koseki-B3LYP").upgrade))

    # --- D -----------------------------------------------------------------------
    if k == "biradical":
        sep = p.centre_separation()
        c = Check("zero-field splitting D", "resolves the two triplet lines", "approximate",
                  "distributed point dipoles over the spin density", "D/point-dipole",
                  upgrade=accuracy.get("D/point-dipole").upgrade,
                  measure="frozen-solution triplet cw EPR: outer turning points are 2|D| apart; the half-field line "
                          "confirms the triplet")
        c.notes.append("one benchmark (biverdazyl, ×1.28 planar); ±30 % used")
        if sep is not None and sep < 5.0:
            c.notes.append(f"centres {sep:.1f} A apart: point dipole unreliable")
        checks.append(c)
    elif k == "monoradical":
        checks.append(Check("zero-field splitting D", "—", "n/a", "zero for S = 1/2", None))

    # --- hyperfine ---------------------------------------------------------------
    if k in ("monoradical", "biradical"):
        checks.append(Check("hyperfine tensors", "linewidth; encoding; T2 bath", "computed" if light else "approximate",
                            "UKS B3LYP Fermi contact + spin dipolar", "A/FC+SD-B3LYP",
                            ["lower bound on the size of A (6-31G(d,p))"], accuracy.get("A/FC+SD-B3LYP").upgrade,
                            measure="cw EPR line pattern (large couplings); ENDOR or HYSCORE (small couplings)"))

    if k == "biradical":
        checks.append(Check("14N / strongly coupled nuclei", "clean two-level qubit line", "computed",
                            "CCE with full hyperfine + DFT quadrupole (ESEEM step)", None,
                            ["triplet lines involve m_S = 0, where nuclei feel no hyperfine field: expect deep "
                             "ESEEM from nuclei whose coupling A greatly exceeds their Larmor frequency"],
                            "EPR/ENDOR-quality hyperfine and quadrupole (larger basis); explicit electron-nuclear gate design",
                            measure="three-pulse ESEEM or HYSCORE at two bands; compare Hahn-echo decays at X and Q band"))

    # --- T2 ----------------------------------------------------------------------
    c = Check("T2 (Hahn echo)", "criterion 3 and gate fidelity", "computed", "PyCCE CCE-2, nuclear bath",
              "T2/CCE2-random-solvent", upgrade=accuracy.get("T2/CCE2-random-solvent").upgrade,
              measure="two-pulse echo decay at the operating temperature, at two spin concentrations "
                      "(removes instantaneous diffusion); vs temperature if the molecule has methyl groups")
    nme = p.methyl_groups()
    if nme:
        c.notes.append(f"{nme} methyl group(s): valid only at low T (methyl rotation not modelled)")
    if k in ("metal", "lanthanide"):
        c.status = "approximate"
        c.notes.append("needs g and A supplied from literature")
    checks.append(c)

    # --- T1, readout ----------------------------------------------------------------
    checks.append(Check("T1", "T2 ceiling; repetition rate; initialisation", "not_computed", "toy model only",
                        "T1/toy", ["the report states the T1 needed instead"], accuracy.get("T1/toy").upgrade,
                        measure="inversion recovery or saturation recovery vs temperature, first: it sets the shot "
                                "repetition time (≥ 5·T1) for every other pulse experiment"))
    checks.append(Check("readout channel", "criterion 5", "not_computed", "—", None,
                        ["optical or spin-dependent chemistry: not a spin-Hamiltonian property"],
                        "excited-state calculation (TD-DFT) for an optical readout route",
                        measure="UV-vis absorption and fluorescence first; optically detected magnetic resonance "
                                "if the radical fluoresces"))
    return dict(kind=k, cost=cost, nbf=p.nbf, blockers=blockers, checks=checks, methyls=nme)


def report(p: Profile, title: str = "") -> str:
    a = assess(p)
    lines = [f"## Applicability: {title or 'molecule'}", "",
             f"- Class: **{a['kind']}**, {p.n_atoms} atoms, multiplicity {p.multiplicity}, elements {sorted(p.elements)}",
             f"- Size: {a['nbf']} basis functions (6-31G(d,p)); {a['cost']}"]
    if p.centres():
        lines.append(f"- Radical centres (atom indices): {p.centres()}"
                     + (f", separation {p.centre_separation():.2f} Å" if p.centre_separation() else ""))
    for b in a["blockers"]:
        lines.append(f"- ⚠ {b}")
    lines += ["", "| Observable | Needed for | Status | Method | Notes | Better with |", "|---|---|---|---|---|---|"]
    lines += [c.row() for c in a["checks"]]
    return "\n".join(lines)
