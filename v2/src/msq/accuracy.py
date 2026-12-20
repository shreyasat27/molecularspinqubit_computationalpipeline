"""Method accuracy, measured on this pipeline's own benchmarks.

Every computed number that enters the scorecard is widened to an interval using
the error seen when the same method was run on a molecule with a measured value.
These are *our* benchmarks (results/ files named in each entry), not literature
claims, and most rest on one or two molecules: they are honest error bars, not a
statistical calibration.  When a benchmark is added, extend the entry and the
interval follows automatically.

Error models
  "factor": true value in [x / f_lo_inv, x * f_hi]  (multiplicative, same sign)
  "abs"   : true value in [x - a, x + a]
  "shift" : interval on the shift from a reference (g - g_e), in absolute units
"""
from __future__ import annotations

from dataclasses import dataclass, field

from .params import Parameter


@dataclass(frozen=True)
class Benchmark:
    system: str
    computed: float
    measured: float
    unit: str
    source: str           # results file or notebook in this project
    reference: str        # where the measured value comes from

    @property
    def ratio(self) -> float:
        return self.measured / self.computed


@dataclass(frozen=True)
class MethodAccuracy:
    observable: str
    method: str
    model: str                       # "factor" | "abs" | "shift"
    lo: float                        # factor: lower multiplier; abs/shift: lower offset
    hi: float                        # factor: upper multiplier; abs/shift: upper offset
    benchmarks: tuple[Benchmark, ...]
    valid_for: str
    not_valid_for: str
    upgrade: str                     # what would do better, and what it needs
    notes: str = ""
    add_lo: float = 0.0              # factor model only: also allow x + add_lo ... x + add_hi
    add_hi: float = 0.0              # (an absolute error that matters when x is small)

    def interval(self, x: float) -> tuple[float, float]:
        if self.model == "factor":
            a, b = x * self.lo, x * self.hi
            a, b = min(a, b, x + self.add_lo), max(a, b, x + self.add_hi)
        else:
            a, b = x + self.lo, x + self.hi
        return (min(a, b), max(a, b))

    def parameter(self, name: str, x: float, unit: str, source: str) -> Parameter:
        lo, hi = self.interval(x)
        lo, hi = min(lo, x), max(hi, x)
        return Parameter(name, x, unit, f"computed: {source}", kind="computed", lo=lo, hi=hi,
                         note=f"interval from method accuracy '{self.observable} / {self.method}'")


REGISTRY: dict[str, MethodAccuracy] = {}


def _reg(key: str, m: MethodAccuracy):
    REGISTRY[key] = m


_reg("J/BS-B3LYP", MethodAccuracy(
    observable="exchange J", method="BS-DFT B3LYP(VWN3)/6-31G(d,p), Yamaguchi",
    model="factor", lo=1 / 4, hi=1.1,
    benchmarks=(
        Benchmark("biverdazyl (planar, crystal)", -568.8, -380.0, "cm-1",
                  "results/biverdazyl/summary.md", "Brook et al., J. Phys. Chem. 100, 2066 (1996)"),
        Benchmark("1,4-phenylene bis(verdazyl) (X-ray)", -44.25, -14.9, "cm-1",
                  "results/bisverdazyl/J_para_B3LYP.json",
                  "Gilroy et al., J. Org. Chem. 72, 8062 (2007), via Gilroy thesis and Bodzioch 2024"),
        Benchmark("1,3-phenylene bis(verdazyl) (X-ray)", 35.97, 9.65, "cm-1",
                  "results/bisverdazyl/J_meta_B3LYP.json",
                  "Gilroy et al., J. Org. Chem. 72, 8062 (2007), via Gilroy thesis and Bodzioch 2024"),
    ),
    valid_for="two localised S=1/2 radical centres; organic, light atoms; sign reliable on all three benchmarks",
    not_valid_for="strongly multireference diradicals (<S2>_BS far from 1), >2 spin centres, metals",
    upgrade="CASSCF/NEVPT2 on the radical pi orbitals: built in (Pipeline(nevpt2=True), msq screen --nevpt2), see 'J/CASSCF-NEVPT2'; a range-separated or higher-exact-exchange "
            "functional benchmarked on the same three molecules",
    notes="B3LYP over-estimates |J| on every benchmark: x1.5 for the strongly coupled biverdazyl (-380 cm-1), "
          "x3.0 and x3.7 for the weakly coupled, phenylene-bridged bis(verdazyl)s (-14.9 and +9.65 cm-1). The error "
          "grows as coupling weakens, so for |J| below ~50 cm-1 the computed value is best read as an upper bound "
          "and roughly x0.3 as the central estimate. The 1(c) geometry spread (B3LYP: 4.9 vs 9.5 cm-1 at two published "
          "geometries) is a separate, geometry error; it enters through the geometry choice."))

# Smallest |J| that broken-symmetry DFT resolves here: the HS-BS energy difference must exceed ten
# times the SCF energy convergence threshold (1e-9 Eh), i.e. 1e-8 Eh.  Below that the pipeline reports
# only an upper bound on |J|, with unknown sign.  (Set from the convergence threshold, not yet from a
# repeated-run noise test.)
J_FLOOR_EH = 1e-8
J_FLOOR_CM = J_FLOOR_EH * 219474.6313632


_reg("J/CASSCF-NEVPT2", MethodAccuracy(
    observable="exchange J", method="SA-CASSCF + SC-NEVPT2, pi active space chosen by natural occupation "
                                    "(0.02-1.98), 6-31G(d,p) cart, DF",
    model="factor", lo=0.75, hi=1.6, add_lo=0.0, add_hi=4.0,
    benchmarks=(
        Benchmark("biverdazyl (planar, crystal)", -481.43, -380.0, "cm-1",
                  "results/multiref/biverdazyl.json", "Brook et al., J. Phys. Chem. 100, 2066 (1996)"),
        Benchmark("1,4-phenylene bis(verdazyl) (X-ray)", -18.74, -14.9, "cm-1",
                  "results/multiref/para.json", "Gilroy et al., J. Org. Chem. 72, 8062 (2007)"),
        Benchmark("1,3-phenylene bis(verdazyl) (X-ray)", 6.43, 9.65, "cm-1",
                  "results/multiref/meta.json", "Gilroy et al., J. Org. Chem. 72, 8062 (2007)"),
    ),
    valid_for="organic biradicals whose two radicals are pi systems of >= 3 atoms each, |J| up to ~1000 cm-1",
    not_valid_for="radicals with sigma spin, metals, more than two spin centres; bridges that carry spin of their own",
    upgrade="bridge pi orbitals in the active space (DMRG-NEVPT2 or larger CAS), QD-NEVPT2, a larger basis",
    notes="Three benchmarks, all verdazyls; sign right on all three. The measured J was above (more positive than) "
          "the computed one every time: by 101 cm-1 for the biverdazyl (x0.79) and by 3.2-3.8 cm-1 for the "
          "phenylene-bridged pair, possibly because the bridge pi orbitals are not active. Hence the interval: "
          "x0.75-1.6, widened upward by 4 cm-1 for weak couplings. Not yet tested on nitroxides."))


def j_parameter(J_cm: float, source: str, method: str = "J/BS-B3LYP") -> Parameter:
    """Computed J as a scorecard parameter: benchmark interval, or +-floor when |J| is unresolvable."""
    if method != "J/BS-B3LYP":
        return get(method).parameter("J", J_cm, "cm-1", source)
    if abs(J_cm) < J_FLOOR_CM:
        return Parameter("J", J_cm, "cm-1", f"computed: {source}", kind="computed", lo=-J_FLOOR_CM,
                         hi=J_FLOOR_CM, note=f"|J| below the BS-DFT resolution ({J_FLOOR_CM:.4f} cm-1): "
                                             "upper bound only, sign unknown")
    return get("J/BS-B3LYP").parameter("J", J_cm, "cm-1", source)


_reg("J/BS-M06", MethodAccuracy(
    observable="exchange J", method="BS-DFT M06/6-31G(d,p), Yamaguchi",
    model="factor", lo=0.9, hi=1.1,
    benchmarks=(
        Benchmark("1(c), like-for-like reproduction of published M06", 12.92, 13.16, "cm-1",
                  "results/validation_J_1c.md", "Bhattacharya et al., IJQC 115, 1561 (2015), SI Table S4"),
    ),
    valid_for="as for B3LYP; reproduces published M06 numbers",
    not_valid_for="as for B3LYP",
    upgrade="as for B3LYP",
    notes="This is a reproduction of another calculation, not a comparison with experiment."))

_reg("g/Koseki-B3LYP", MethodAccuracy(
    observable="g shift (each principal value)", method="UKS B3LYP/6-31G(d,p), 1e SOC with Koseki charges, CPKS",
    model="shift", lo=-0.0006, hi=0.0006,
    benchmarks=(
        Benchmark("TEMPO g_x", 2.01008, 2.00955, "", "results/gtensor/tempo.json",
                  "Gurgenidze, Krylov & Takahashi, JPCL 16, 5906 (2025)"),
        Benchmark("TEMPO g_y", 2.00637, 2.00632, "", "results/gtensor/tempo.json", "same"),
        Benchmark("TEMPO g_z", 2.00210, 2.00240, "", "results/gtensor/tempo.json", "same"),
    ),
    valid_for="H, B, C, N, O, F (Koseki charges for Z <= 10, benchmarked on a nitroxide)",
    not_valid_for="Z > 10 (S, Cl, Br, metals): Koseki charges exist up to Z = 18 in pyscf but are untested here; "
                  "heavier atoms need a full two-electron or relativistic treatment",
    upgrade="SOMF(1X) or CASSCF g (ORCA) for heavy-atom or metal radicals",
    notes="pyscf-properties' bare-charge + SSO+SOO option is wrong by ~45 % on TEMPO; do not use it."))

_reg("A/FC+SD-B3LYP", MethodAccuracy(
    observable="hyperfine principal values", method="UKS B3LYP/6-31G(d,p), Fermi contact + spin dipolar",
    model="factor", lo=1.0, hi=1.25,
    benchmarks=(
        Benchmark("TEMPO 14N A_zz", 84.35, 98.1, "MHz", "results/gtensor/tempo.json",
                  "Gurgenidze, Krylov & Takahashi, JPCL 16, 5906 (2025)"),
        Benchmark("TEMPO 14N A_xx", 17.03, 19.2, "MHz", "results/gtensor/tempo.json", "same"),
    ),
    valid_for="first-row nuclei; 6-31G(d,p) has no core-polarisation functions, so it under-estimates",
    not_valid_for="heavy nuclei (relativistic contact term); 13C/1H with near-zero spin density (sign uncertain)",
    upgrade="EPR-II/EPR-III or IGLO basis; PSO/SOC correction for heavy atoms",
    notes="Pipeline value is a lower bound on |A|."))

_RANK = "results/ranking/ranking.json"
_CAN = "Canarie et al., J. Phys. Chem. Lett. 11, 3396 (2020), Fig. 3"
_JAHN = "Jahn et al., J. Phys. Chem. Lett. 13, 5474 (2022), Fig. 3: fitted law 93 µs·[1H/M]^-0.65 (not single points)"
_BAH = "Bahrenberg et al., Magn. Reson. 2, 161 (2021), Table 2 (94.9 GHz, 25 K, 100 µM)"

# T2: three regimes, chosen by t2_key().  CCE with a random static proton bath is right to
# x0.6-1.5 when solvent protons dominate; in deuterated glass the error depends on what is left.
_reg("T2/CCE2-random-solvent", MethodAccuracy(
    observable="Hahn-echo T2, protonated glass (solvent 1H >= 80 M)",
    method="PyCCE CCE-2, DFT hyperfine, random solvent protons",
    model="factor", lo=0.6, hi=1.5,
    benchmarks=(
        Benchmark("d18-TEMPO, 1:1 H2O:glycerol, Q band (solvent-only bath)", 2.92, 4.23, "us",
                  "results/cce/tempo_benchmark.json", _CAN),
        Benchmark("TEMPO, 1:1 H2O:glycerol, Q band (full pipeline)", 3.27, 4.33, "us", _RANK, _CAN),
        Benchmark("d18-TEMPO, 1:1 H2O:glycerol, Q band (full pipeline)", 3.28, 4.23, "us", _RANK, _CAN),
        Benchmark("3-maleimido-PROXYL, 80:20 H2O:glycerol, W band, 100 % 1H", 3.37, 2.14, "us", _RANK, _BAH),
        Benchmark("3-maleimido-PROXYL, 80:20 H2O:glycerol, W band, 75 % 1H", 4.20, 2.72, "us", _RANK, _BAH),
    ),
    valid_for="dilute radicals in protonated frozen glass at low T, where solvent-proton spin diffusion limits T2",
    not_valid_for="deuterated glasses (see the two deuterated entries), concentrated solids (electron-electron "
                  "dipolar bath), T above ~50-80 K (methyl rotation, T1 limit), molecules where T1 < T2",
    upgrade="MD-sampled solvation shell; electron spin bath (PyCCE or MolForge) for crystals",
    notes="Error has both signs: TEMPO (Q band, 20 K) comes out ~25 % short, the PROXYL (W band, 25 K) ~55 % long."))

_reg("T2/CCE2-deut-glass", MethodAccuracy(
    observable="Hahn-echo T2, deuterated glass (solvent 1H < 80 M), molecule without protonated methyls",
    method="PyCCE CCE-2, DFT hyperfine, random solvent 1H/2H",
    model="factor", lo=0.85, hi=3.0,
    benchmarks=(
        Benchmark("d18-TEMPO, 1:1 H2O:glycerol, 30 M 1H", 10.88, 10.19, "us", _RANK, _JAHN),
        Benchmark("d18-TEMPO, 1:1 H2O:glycerol, 10 M 1H", 23.68, 20.82, "us", _RANK, _JAHN),
        Benchmark("d18-TEMPO, 1:1 H2O:glycerol, 3 M 1H", 32.01, 45.54, "us", _RANK, _JAHN),
        Benchmark("d18-TEMPO, 1:1 H2O:glycerol, 1 M 1H", 32.19, 93.0, "us", _RANK, _JAHN),
    ),
    valid_for="as for protonated glass; down to ~10 M 1H the prediction is within 15 %",
    not_valid_for="molecules with protonated methyl groups (separate entry)",
    upgrade="2H nuclear quadrupole in the bath (suppresses deuteron flip-flops); measured values at <10 M 1H",
    notes="Below ~10 M 1H the computed T2 levels off near 32 µs, set by the deuteron bath, while the measured "
          "T2 keeps rising: likely because the model leaves out the 2H quadrupole coupling that slows deuteron "
          "flip-flops (our hypothesis). One molecule, and the comparison is with Jahn's fitted law."))

_reg("T2/CCE2-deut-glass-CH3", MethodAccuracy(
    observable="Hahn-echo T2, deuterated glass (solvent 1H < 80 M), molecule with protonated methyls",
    method="PyCCE CCE-2, DFT hyperfine, random solvent 1H/2H, static methyl protons",
    model="factor", lo=0.15, hi=0.6,
    benchmarks=(
        Benchmark("3-maleimido-PROXYL, 80:20 H2O:glycerol, W band, 50 % 1H", 6.18, 3.31, "us", _RANK, _BAH),
        Benchmark("3-maleimido-PROXYL, 80:20 H2O:glycerol, W band, 25 % 1H", 11.19, 4.29, "us", _RANK, _BAH),
        Benchmark("3-maleimido-PROXYL, 80:20 H2O:glycerol, W band, 0 % 1H", 36.48, 6.4, "us", _RANK, _BAH),
    ),
    valid_for="ordering of deuteration variants only; the size of the gain is over-predicted",
    not_valid_for="quantitative T2 once the solvent is deuterated",
    upgrade="methyl rotation/tunnelling in the bath dynamics; deuterated methyls in the experiment",
    notes="Measured T2 gains far less from solvent deuteration than predicted (x3.0 vs x10.8 from 100 % to 0 % "
          "1H), and the 0 % decay is strongly stretched (n = 0.65): another mechanism limits T2 once the "
          "solvent is deuterated. Instantaneous diffusion at 100 µM (T_ID >= 20 µs) explains at most part of it; "
          "the protonated methyls, whose rotation CCE does not model, are our main suspect."))


def t2_key(proton_conc_M: float, protonated_methyls: bool) -> str:
    """Accuracy entry for a T2 prediction, by solvent 1H concentration and molecule."""
    if proton_conc_M >= 80.0:
        return "T2/CCE2-random-solvent"
    return "T2/CCE2-deut-glass-CH3" if protonated_methyls else "T2/CCE2-deut-glass"

_reg("D/point-dipole", MethodAccuracy(
    observable="zero-field splitting D", method="distributed point dipoles over the DFT spin density (two centres)",
    model="factor", lo=0.7, hi=1.3,
    benchmarks=(
        Benchmark("biverdazyl |D|, planar geometry", 0.0485, 0.038, "cm-1", "results/zfs/zfs_benchmark.json",
                  "Brook et al., J. Phys. Chem. 100, 2066 (1996), frozen CHCl3"),
        Benchmark("BTurea |D| (spins 11.8 A apart)", 48.3, 52.8, "MHz", "results/bturea/comparison.json",
                  "Hu et al., J. Chem. Phys. 128, 052302 (2008), Table II: d = 35.2 +- 1.9 MHz, D = 1.5 d"),
    ),
    valid_for="two radical centres, each localised on its own fragment; light atoms",
    not_valid_for="spin-orbit D (heavy atoms, metals); centres sharing atoms",
    upgrade="full McWeeny-Mizuno spin-spin D with density fitting (needs a DF implementation); CASSCF for metals",
    notes="Experiment is in solution, where the biverdazyl is probably twisted: computed |D| is 0.043 cm-1 at 30 "
          "and 0.034 at 60 degrees, bracketing 0.038. A single point dipole gives 0.049-0.051 at every twist. "
          "BTurea's distance comes out 3 % long, which by itself accounts for its low D. Two benchmarks only."))

_reg("T1/toy", MethodAccuracy(
    observable="T1", method="phenomenological direct + Raman + Orbach toy",
    model="factor", lo=1.0, hi=1.0, benchmarks=(),
    valid_for="nothing quantitative: only states the T1 a molecule would need",
    not_valid_for="any prediction",
    upgrade="ab initio spin-phonon relaxation (MolForge; Lunghi, Sci. Adv. 2022): needs a crystal structure, "
            "periodic phonons and spin-Hamiltonian derivatives (HPC)",
    notes="Never used as a value in the scorecard."))


def get(key: str) -> MethodAccuracy:
    return REGISTRY[key]


def table() -> str:
    head = "| Observable | Method | Error model | Benchmarks | Not valid for | Upgrade |\n|---|---|---|---|---|---|"
    rows = []
    for m in REGISTRY.values():
        if m.model == "factor":
            em = f"× {m.lo:.2g} – {m.hi:.2g}"
        else:
            em = f"{m.lo:+.2g} … {m.hi:+.2g}"
        b = "; ".join(f"{x.system}: {x.computed:g} vs {x.measured:g} {x.unit}" for x in m.benchmarks) or "none yet"
        rows.append(f"| {m.observable} | {m.method} | {em} | {b} | {m.not_valid_for} | {m.upgrade} |")
    return "\n".join([head] + rows)
