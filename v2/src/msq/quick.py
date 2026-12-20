"""Known values in, qubit verdict out: the part of msq that needs no DFT (numpy only).

    from msq.quick import evaluate, markdown
    r = evaluate({"kind": "one", "g": 2.0061, "A_MHz": 98.1, "T2_us": 4.33, "B_T": 1.2, "T_K": 20})
    print(markdown(r))

The website (docs/ in the repository) runs this same file in the browser.

Input keys.  Every value marked * also accepts KEY_pm, a symmetric uncertainty in the same unit.
  kind        "one" (one S = 1/2 radical) or "two" (biradical)
  g*          isotropic g, or g of centre 1
  g2*         g of centre 2 (biradical; default: the same as g)
  A_MHz*      largest hyperfine principal value, MHz (optional)
  J*, J_unit, J_conv   exchange; unit cm-1 | MHz | GHz | K; Hamiltonian "-2J" (default) | "-J" | "+J" | "+2J"
  D_MHz*      triplet zero-field splitting D, MHz; or
  R_A*        distance between the two spins in angstrom (D from the point-dipole formula)
  E_MHz*      rhombic term (default 0)
  T2_us*, T1_us*       coherence and relaxation times (optional: the criteria that need them stay uncertain)
  B_T, T_K, t_pi_ns    field (0.34), temperature (4), free-spin pi-pulse length (16)

Nothing is filled in silently: defaults and missing values are listed in the result.
"""
from __future__ import annotations

import math

import numpy as np

from . import experiment, scorecard, units
from .encoding import choose_encoding
from .params import Parameter, ParameterSet
from .spectrum import levels_vs_field

THRESHOLDS = [("f_min", 1.0, "window 1-100 GHz"), ("f_max", 100.0, "window 1-100 GHz"),
              ("isolation_factor", 10.0, "line separation >= 10x Rabi frequency (heuristic)"),
              ("polarisation_min", 0.5, "majority thermal polarisation (heuristic)"),
              ("coherence_ratio_min", 1e4, "DiVincenzo 2000: decoherence/gate time ~1e4"),
              ("fidelity_min", 0.999, "single-qubit gate target (heuristic)")]
ENCODINGS = {"single_spin": "one electron spin, flipped between its two states",
             "triplet": "two levels of the coupled triplet (S = 1)",
             "two_qubits": "two separate qubits, one on each radical, coupled by J",
             "S-T0": "the mixed singlet–triplet pair (S and T₀)"}
MEASURE = {"T2": ("T2", "Hahn-echo decay in a dilute frozen glass, or compute it with `msq screen`"),
           "T1": ("T1", "inversion or saturation recovery at the working temperature"),
           "A_max": ("hyperfine", "the splitting in the continuous-wave spectrum, or ENDOR"),
           "J": ("J", "triplet EPR intensity against temperature, or SQUID; for very weak J, fluid-solution EPR"),
           "D": ("D", "the splitting of the frozen-solution spectrum, or DEER for the distance")}


class InputError(ValueError):
    """A value is missing, not a number, or physically impossible; the message says which."""


def _num(v, key, label, default=None, positive=False):
    x = v.get(key)
    if x is None or (isinstance(x, str) and not x.strip()):
        return default
    try:
        x = float(x)
    except (TypeError, ValueError):
        raise InputError(f"{label} must be a number, got {x!r}.") from None
    if not math.isfinite(x):
        raise InputError(f"{label} must be a finite number.")
    if positive and x <= 0:
        raise InputError(f"{label} must be greater than zero.")
    return x


def _range(v, key, label, default=None, positive=False):
    """(value, lo, hi) or None."""
    x = _num(v, key, label, default, positive)
    if x is None:
        return None
    pm = _num(v, key + "_pm", f"The uncertainty of {label}", 0.0)
    if pm < 0:
        raise InputError(f"The uncertainty of {label} cannot be negative.")
    if positive and x - pm <= 0:
        raise InputError(f"The uncertainty of {label} reaches zero; use a smaller one.")
    return x, x - pm, x + pm


def parameters(v: dict) -> tuple[ParameterSet, list[str]]:
    """ParameterSet for the scorecard and a list of the assumptions made."""
    kind = v.get("kind", "one")
    if kind not in ("one", "two"):
        raise InputError("kind must be 'one' (one radical) or 'two' (biradical).")
    ps, assumed = ParameterSet(v.get("name") or "molecule"), []
    src = "your input"

    def add(name, unit, r, f=1.0, source=src):
        a, b = sorted((r[1] * f, r[2] * f))
        ps.add(Parameter(name, r[0] * f, unit, source, lo=a, hi=b))

    g = _range(v, "g", "g", positive=True)
    if g is None:
        g = (units.G_E,) * 3
        assumed.append(f"g not given: free-electron value {units.G_E:.4f} used.")
    add("g1", "", g)
    if kind == "two":
        g2 = _range(v, "g2", "g of the second radical", positive=True)
        if g2 is None:
            g2 = (g[0],) * 3
            assumed.append("g of the second radical not given: taken equal to the first (Δg = 0).")
        add("g2", "", g2)
        J = _range(v, "J", "J")
        if J is None:
            raise InputError("A biradical needs J, the exchange coupling. If you don't have it, "
                             "measure it or compute it with `msq screen`.")
        unit, conv = v.get("J_unit") or "cm-1", v.get("J_conv") or "-2J"
        if unit not in ("cm-1", "MHz", "GHz", "K"):
            raise InputError("J_unit must be cm-1, MHz, GHz or K.")
        if conv not in ("-2J", "-J", "+J", "+2J"):
            raise InputError("J_conv must be -2J, -J, +J or +2J.")
        f = units.convert_exchange(1.0, conv) * units.convert(1.0, unit, "cm-1")
        add("J", "cm-1", J, f, src + ("" if conv == "-2J" else f" (converted from H = {conv} S1·S2)"))
        D = _range(v, "D_MHz", "D")
        if D is not None:
            add("D", "GHz", D, 1e-3)
        else:
            R = _range(v, "R_A", "The distance between the spins", positive=True)
            if R is None:
                raise InputError("A biradical needs D, or the distance between the two spins to estimate D from.")
            d = [-1.5e-3 * units.dipolar_constant_mhz(r / 10, g[0], g2[0]) for r in R]
            ps.add(Parameter("D", d[0], "GHz", "point dipoles at your distance", lo=min(d), hi=max(d)))
            assumed.append(f"D = {d[0] * 1e3:.4g} MHz estimated from the distance (point dipoles).")
        E = _range(v, "E_MHz", "E", 0.0)
        if max(abs(E[1]), abs(E[2])) > max(abs(x) for x in ps["D"].interval) * 1e3 / 3 * (1 + 1e-9):
            raise InputError("|E| cannot be larger than |D|/3.")
        add("E", "GHz", E, 1e-3)
    A = _range(v, "A_MHz", "The hyperfine coupling")
    if A is not None and A[0] != 0:
        a = sorted(abs(x) for x in A[1:]) if A[1] * A[2] > 0 else [0.0, max(abs(A[1]), abs(A[2]))]
        ps.add(Parameter("A_max", abs(A[0]), "MHz", src, lo=a[0], hi=a[1]))
    elif A is None:
        assumed.append("Hyperfine not given: left out of the encoding choice.")
    T2, T1 = _range(v, "T2_us", "T2", positive=True), _range(v, "T1_us", "T1", positive=True)
    if T1 and T2 and T2[2] > 2 * T1[1]:
        raise InputError("T2 cannot be longer than 2 × T1 (check the values, units and uncertainties).")
    if T2:
        add("T2", "ns", T2, 1e3)
    if T1:
        add("T1", "ns", T1, 1e3)
    elif T2:
        assumed.append("T1 not given: assumed long enough not to matter.")
    for key, name, unit, default, label in (("B_T", "B", "T", 0.34, "The field"),
                                            ("T_K", "T", "K", 4.0, "The temperature")):
        ps.add(Parameter(name, _num(v, key, label, default, positive=True), unit, "condition: " + src, kind="condition"))
    tp = _num(v, "t_pi_ns", "The pulse length", 16.0, positive=True)
    ps.add(Parameter("B1", 0.5 / tp / units.zeeman_ghz(units.G_E, 1.0) * 2, "T",
                     f"condition: {tp:g} ns free-spin pi pulse", kind="condition"))
    for n, x, s in THRESHOLDS:
        ps.add(Parameter(n, x, "", s, kind="threshold"))
    return ps, assumed


def evaluate(v: dict) -> dict:
    """Everything the website shows, as plain JSON-ready values."""
    ps, assumed = parameters(v)
    two = "J" in ps
    res = scorecard.evaluate(ps)
    val = lambda n: ps[n].value if n in ps else None
    B, T, g = val("B"), val("T"), val("g1")
    f = res["data"]["f"]
    model = scorecard.build_model({n: val(n) for n in scorecard.CORNER_NAMES})
    enc = choose_encoding(model, (0, 0, B))
    electronic = scorecard.build_model({**{n: val(n) for n in scorecard.CORNER_NAMES}, "A_max": None})
    fields = np.linspace(0, 1.5 * B, 61)
    E = levels_vs_field(electronic, fields)
    plain = []
    for x in res["verdicts"]:
        plain.append(dict(criterion=x.criterion, verdict=x.verdict, observable=x.observable, lo=x.lo, hi=x.hi,
                          unit=x.unit, threshold=x.threshold, text=_explain(x, ps, res)))
    out = dict(
        name=ps.label, kind="two" if two else "one", verdicts=plain, encodings=res["encodings"],
        encoding=" or ".join(ENCODINGS[e] for e in res["encodings"]) if res["encodings"] else "none found",
        encoding_notes=sorted(set(enc.warnings)),
        qubit_GHz=[min(f), max(f)] if f else None,
        bands=[dict(band=b, GHz=nu, field_mT=experiment.field_mT(nu, g),
                    polarisation=float(np.tanh(units.H_PLANCK * nu * 1e9 / (2 * units.K_B * T))))
               for b, nu in experiment.BANDS],
        levels=dict(field_T=fields.tolist(), GHz=E.T.tolist()),
        assumed=assumed,
        parameters=[dict(name=p.name, value=p.value, lo=p.interval[0], hi=p.interval[1], unit=p.unit,
                         source=p.source) for p in ps.params.values() if p.kind == "literature"],
        conditions=dict(B_T=B, T_K=T, t_pi_ns=0.5 / (val("B1") * units.zeeman_ghz(units.G_E, 1.0) / 2)),
        next=[dict(quantity=MEASURE[n][0], how=MEASURE[n][1]) for n in (("T2", "T1", "A_max") if not two else
              ("T2", "T1", "A_max", "D")) if n not in ps or (n == "D" and "dipole" in ps[n].source)],
    )
    if two:
        J = ps["J"]
        pops = [experiment.triplet_population(j, T) for j in (*J.interval, J.value)]
        out["spin_state"] = dict(J_cm=J.value, gap_K=2 * abs(J.value) * experiment.CM_TO_K,
                                 ground="triplet" if J.value > 0 else "singlet" if J.value < 0 else "degenerate",
                                 triplet_fraction=pops[2], triplet_range=[min(pops), max(pops)],
                                 D_MHz=val("D") * 1e3)
    if "T2" in ps:
        out["max_concentration_uM"] = experiment.max_concentration_uM(ps["T2"].interval[1] * 1e-3)
    return out


def _explain(x, ps, res) -> str:
    """One plain sentence per criterion, with what would change the verdict."""
    def num(y):
        return f"{float(f'{y:.3g}'):,.0f}" if abs(y) >= 1000 else f"{y:.3g}"

    def rng(a, b, fmt=num):
        return fmt(a) if fmt(a) == fmt(b) else f"{fmt(a)}–{fmt(b)}"

    f = res["data"]["f"]
    if x.lo is None and x.number != 5:
        if x.number in (3, 4) and "T2" not in ps:
            return "Needs T2. Nothing is guessed in its place."
        return "No allowed microwave line was found for this qubit at this field."
    if x.number == 1:
        s = f"The qubit line is at {rng(x.lo, x.hi)} GHz."
        if x.verdict == "pass":
            return s + " It is in a usable range and stands clear of other lines."
        if "S-T0" in res["encodings"] and x.lo < 1:
            return s + (" The singlet–triplet splitting is set by J, D and the hyperfine coupling, not by the field, "
                        "and here it reaches below the 1–100 GHz window, so it can't be driven directly with standard pulses.")
        if x.hi < 1 or x.lo > 100:
            return s + " That is outside the 1–100 GHz window; change the field."
        return s + " A neighbouring line is too close for this pulse in some or all of the range; use a longer, softer pulse."
    if x.number == 2:
        Tmax = units.H_PLANCK * float(np.mean(f)) * 1e9 / (2 * units.K_B * np.arctanh(0.5))
        s = f"At {ps['T'].value:g} K the thermal polarisation is {rng(100 * x.lo, 100 * x.hi)} %."
        return s if x.verdict == "pass" else s + (f" Cooling alone would need about {Tmax:.2g} K at this field; "
                                                 "a higher field, or optical or chemical polarisation, also helps.")
    if x.number == 3:
        tpi = ps["T2"].value / float(np.median(res["data"]["ratio"]))
        s = f"About {rng(x.lo, x.hi)} π pulses fit into T2; the target is 10,000."
        return s if x.verdict == "pass" else s + f" That needs T2 of about {num(1e4 * tpi * 1e-3)} µs with this pulse, or faster pulses."
    if x.number == 4:
        s = f"A π pulse reaches {rng(x.lo, x.hi, lambda y: f"{np.floor(1e4 * y) / 100:.2f}")} % fidelity (target 99.9 %)."
        if "two_qubits" in res["encodings"]:
            return s + " J can drive a two-qubit gate between the radicals."
        return s + " A two-qubit gate would need a second, coupled spin, which these values don't describe."
    return "Single-molecule readout can't be judged from these values; it needs an optical or electrical readout scheme."


def markdown(r: dict) -> str:
    """Text report of evaluate()."""
    L = [f"# Qubit check: {r['name']}", "",
         f"Conditions: {r['conditions']['B_T']:g} T, {r['conditions']['T_K']:g} K, {r['conditions']['t_pi_ns']:.3g} ns π pulse.",
         f"Qubit: {r['encoding']}.", "", "| Criterion | Verdict | Why |", "|---|---|---|"]
    L += [f"| {v['criterion']} | **{v['verdict']}** | {v['text']} |" for v in r["verdicts"]]
    L += ["", "## Where to look", "", "| Band | Frequency (GHz) | Field (mT) | Thermal polarisation |", "|---|---|---|---|"]
    L += [f"| {b['band']} | {b['GHz']:g} | {b['field_mT']:.1f} | {100 * b['polarisation']:.2g} % |" for b in r["bands"]]
    if s := r.get("spin_state"):
        L += ["", f"Spin state: J = {s['J_cm']:.4g} cm⁻¹ (H = −2J S₁·S₂), singlet–triplet gap {s['gap_K']:.3g} K, "
                  f"{s['ground']} lowest, {100 * s['triplet_fraction']:.3g} % of molecules in the triplet."]
    if "max_concentration_uM" in r:
        L += ["", f"Keep the spin concentration below about {r['max_concentration_uM']:.0f} µM, or instantaneous "
                  "diffusion starts to shorten the echo decay."]
    if r["encoding_notes"]:
        L += ["", "## Watch out for", ""] + [f"- {n}" for n in r["encoding_notes"]]
    if r["assumed"]:
        L += ["", "## Assumed", ""] + [f"- {n}" for n in r["assumed"]]
    if r["next"]:
        L += ["", "## Worth measuring next", ""] + [f"- {n['quantity']}: {n['how']}." for n in r["next"]]
    L += ["", "## Values used", ""] + [f"- {p['name']} = {p['value']:.5g} {p['unit']} [{p['lo']:.5g}, {p['hi']:.5g}] ({p['source']})"
                                       for p in r["parameters"]]
    return "\n".join(L) + "\n"
