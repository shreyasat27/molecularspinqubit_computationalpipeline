"""DiVincenzo scorecard: pass / fail / uncertain with bounded error bars.

Uncertainty is propagated by evaluating every criterion at all corners of the
parameter intervals (ParameterSet.corners) - a bounding analysis, no assumed
distributions.  A criterion
  * passes    if it passes at every corner,
  * fails     if it fails at every corner,
  * is uncertain otherwise, or when a needed parameter is missing.

Criteria follow DiVincenzo, Fortschr. Phys. 48, 771 (2000):
  1 well-characterised qubit (scalability is out of scope for a single molecule)
  2 initialisation to a fiducial state
  3 decoherence time >> gate time
  4 universal set of gates
  5 qubit-specific measurement

Required parameters (names in the ParameterSet):
  biradical:   J [cm-1], g1, g2, D [GHz], E [GHz], B [T], T [K], B1 [T]
  monoradical: g1, B [T], T [K], B1 [T]   (no J or g2 -> single S = 1/2 model)
Optional: A_max [MHz], T2 [ns], T1 [ns], eseem_depth (coherent nuclear modulation depth, 0-1)
Thresholds (kind="threshold"): f_min, f_max [GHz], isolation_factor,
  polarisation_min, coherence_ratio_min, fidelity_min
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import units
from .dynamics import cz_time_ns, pi_pulse
from .encoding import choose_encoding
from .hamiltonian import Nucleus, OneSpinModel, TwoSpinModel
from .params import ParameterSet
from .spectrum import boltzmann, transitions

CORNER_NAMES = ["J", "g1", "g2", "D", "E", "A_max", "T2", "T1"]


@dataclass
class Verdict:
    number: int
    criterion: str
    observable: str
    threshold: str
    lo: float | None
    hi: float | None
    unit: str
    verdict: str
    notes: list[str] = field(default_factory=list)

    def row(self) -> str:
        val = "n/a" if self.lo is None else (f"{self.lo:.3g}" if np.isclose(self.lo, self.hi) else f"{self.lo:.3g} – {self.hi:.3g}")
        return f"| {self.number} | {self.criterion} | {self.observable} | {val} {self.unit} | {self.threshold} | **{self.verdict}** |"


def _combine(flags: list[bool | None]) -> str:
    if any(f is None for f in flags) or not flags:
        return "uncertain"
    if all(flags):
        return "pass"
    if not any(flags):
        return "fail"
    return "uncertain"


def build_model(v: dict[str, float]):
    if v.get("J") is None and v.get("g2") is None:
        nuclei = [Nucleus("effective", "14N", v["A_max"], 0, "A_max parameter")] if v.get("A_max") else []
        return OneSpinModel(g1=v["g1"], nuclei=nuclei)
    nuclei = []
    if v.get("A_max"):
        # one effective 14N-like nucleus on spin 1 carries the largest hyperfine;
        # used only for the encoding scale, not for linewidths
        nuclei = [Nucleus("effective", "14N", v["A_max"], 0, "A_max parameter")]
    return TwoSpinModel(J_ghz=units.convert(v["J"], "cm-1", "GHz"), g1=v["g1"], g2=v["g2"],
                        D_ghz=v["D"], E_ghz=v["E"], nuclei=nuclei)


def _value(ps: ParameterSet, corner: dict, name: str):
    if name in corner:
        return corner[name]
    p = ps.get(name)
    return None if p is None else p.value


def _spin_part(v, B, T, B1, qubit_line):
    """Everything that depends on the spin Hamiltonian only (not on T2, T1), for one corner."""
    # The effective nucleus (A_max) sets the encoding scale only.  Lines, isolation,
    # Rabi frequency and polarisation use the electronic model: hyperfine sublines
    # of the same electronic transition are covered by a hard pulse, not "other lines".
    enc = choose_encoding(build_model(v), B)
    model = build_model({**v, "A_max": None})
    enc_e = choose_encoding(model, B)
    if enc_e.name == enc.name:
        lines = enc_e.qubit_lines
    else:
        model = build_model(v)
        lines = enc.qubit_lines
    if not lines:
        return enc, None
    pick = min if qubit_line == "lowest" else max
    q = pick(lines, key=lambda t: t.freq_ghz)
    f_rabi = q.rabi_ghz(B1)
    others = [abs(t.freq_ghz - q.freq_ghz) for t in transitions(model, B, min_rel_intensity=1e-3)
              if (t.i, t.j) != (q.i, q.j)]
    iso = min(others) if others else np.inf
    p = boltzmann(np.linalg.eigvalsh(model.H(B)), T)
    pol = (p[q.i] - p[q.j]) / (p[q.i] + p[q.j])
    return enc, (q.freq_ghz, f_rabi, iso, pol, model.J_ghz)


def evaluate(ps: ParameterSet, qubit_line: str = "lowest") -> dict:
    mono = "J" not in ps and "g2" not in ps
    need = ["g1", "B", "T", "B1"] if mono else ["J", "g1", "g2", "D", "E", "B", "T", "B1"]
    missing = [n for n in need if n not in ps]
    if missing:
        raise ValueError(f"missing parameters: {missing}")
    th = {k: ps[k].value for k in ("f_min", "f_max", "isolation_factor", "polarisation_min",
                                   "coherence_ratio_min", "fidelity_min") if k in ps}
    B = (0.0, 0.0, ps["B"].value)
    T = ps["T"].value
    B1 = ps["B1"].value

    rows = {k: [] for k in range(1, 6)}
    data = {k: [] for k in ("f", "iso", "pol", "ratio", "F", "enc", "tcz")}
    encodings = set()
    enc_warnings: set[str] = set()
    spin, gate = {}, {}                  # corners that differ only in T2/T1 share the spin part
    for c in ps.corners(CORNER_NAMES):
        v = {n: _value(ps, c, n) for n in CORNER_NAMES}
        key = tuple(v[n] for n in CORNER_NAMES if n not in ("T2", "T1"))
        if key not in spin:
            spin[key] = _spin_part(v, B, T, B1, qubit_line)
        enc, line = spin[key]
        encodings.add(enc.name)
        enc_warnings.update(enc.warnings)
        if line is None:
            for k in (1, 2, 3, 4):
                rows[k].append(False)
            continue
        f_q, f_rabi, iso, pol, J_ghz = line
        data["f"].append(f_q)
        data["iso"].append(iso / f_rabi)
        # 1: frequency in band and line isolated
        rows[1].append((th["f_min"] <= f_q <= th["f_max"]) and iso >= th["isolation_factor"] * f_rabi)
        # 2: thermal polarisation of the qubit pair
        data["pol"].append(pol)
        rows[2].append(pol >= th["polarisation_min"])
        # 3: T2 / t_pi
        T2, T1 = v.get("T2"), v.get("T1")
        t_pi = 0.5 / f_rabi
        if T2:
            data["ratio"].append(T2 / t_pi)
            rows[3].append(T2 / t_pi >= th["coherence_ratio_min"])
        else:
            rows[3].append(None)
        # 4: single-qubit pi-pulse fidelity (+ two-qubit mechanism)
        if T2:
            if (f_rabi, T1, T2) not in gate:
                gate[f_rabi, T1, T2] = pi_pulse(f_rabi, T1_ns=T1 if T1 else None, T2_ns=T2)["F_avg"]
            F = gate[f_rabi, T1, T2]
            data["F"].append(F)
            single = F >= th["fidelity_min"]
        else:
            single = None
        if enc.name == "two_qubits":
            tcz = cz_time_ns(J_ghz)
            data["tcz"].append(tcz)
            two = None if not T2 else (T2 / tcz >= th["coherence_ratio_min"])
        else:
            two = None   # one molecule = one qudit; a 2-qubit gate needs intermolecular coupling
        rows[4].append(None if single is None or two is None else (single and two))

    def rng(key):
        a = data[key]
        return (float(np.min(a)), float(np.max(a))) if a else (None, None)

    enc_note = f"encoding(s) over the parameter box: {sorted(encodings)}"
    out = []
    lo, hi = rng("f")
    v1 = _combine(rows[1])
    n1 = []
    if "eseem_depth" in ps and ps["eseem_depth"].value > 0.5:
        n1.append(f"nuclear ESEEM depth {ps['eseem_depth'].value:.2f}: the line is not a clean two-level transition "
                  "(electron flips also flip nuclei)")
        if v1 == "pass":
            v1 = "uncertain"
    out.append(Verdict(1, "Well-characterised qubit", "qubit line frequency", f"{th['f_min']:g}–{th['f_max']:g} GHz and isolated ≥ {th['isolation_factor']:g}× Rabi",
                       lo, hi, "GHz", v1,
                       [enc_note, "isolation/Rabi range: %s" % (rng("iso"),), *sorted(enc_warnings), *n1,
                        "scalability not assessed (single molecule)"]))
    lo, hi = rng("pol")
    out.append(Verdict(2, "Initialisation", f"thermal polarisation of qubit pair at {T:g} K", f"≥ {th['polarisation_min']:g}",
                       lo, hi, "", _combine(rows[2]), ["thermal initialisation only; optical/chemical routes not modelled"]))
    lo, hi = rng("ratio")
    out.append(Verdict(3, "Long decoherence time", "T2 / t_pi", f"≥ {th['coherence_ratio_min']:g}",
                       lo, hi, "", _combine(rows[3]),
                       [] if "T2" in ps else ["T2 not supplied: run the PyCCE step (no proxy is used)"]))
    lo, hi = rng("F")
    out.append(Verdict(4, "Universal gates", "pi-pulse F_avg; 2-qubit mechanism", f"F ≥ {th['fidelity_min']:g}; CZ available",
                       lo, hi, "", _combine(rows[4]),
                       ["triplet encoding: intramolecular 2-qubit gate not available; needs intermolecular coupling"
                        if "triplet" in encodings else
                        "single spin: a 2-qubit gate needs a coupled partner spin (nuclear or second radical)"
                        if "single_spin" in encodings else "CZ from secular J"]))
    out.append(Verdict(5, "Qubit-specific measurement", "single-molecule readout channel", "readout channel identified",
                       None, None, "", "uncertain",
                       ["not computable from the spin Hamiltonian; ensemble pulsed EPR is not qubit-specific"]))
    return {"verdicts": out, "encodings": sorted(encodings), "data": data}


def markdown_table(result: dict) -> str:
    head = "| # | Criterion | Observable | Value (bounds) | Threshold | Verdict |\n|---|---|---|---|---|---|"
    return "\n".join([head] + [v.row() for v in result["verdicts"]])
