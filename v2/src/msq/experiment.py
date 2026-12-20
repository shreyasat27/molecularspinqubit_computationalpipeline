"""'Before you go to the spectrometer': turn computed spin parameters into experiment choices.

Everything here is derived from the pipeline's own results (with their benchmark error
bars) plus textbook relations, each stated with its source.  Nothing is invented: where
the pipeline has no number (T1, methyl dynamics, readout), the sheet says what to
measure instead.

Relations used
  resonance field          B = h nu / (g mu_B)
  thermal polarisation     tanh(h nu / 2 k T)
  pulse coverage           a rectangular pi pulse of length t_p excites roughly 1/t_p (FWHM)
  spectral extent          g spread + resolved hyperfine (|A| > 5 MHz, sum of 2I|A|) + small couplings in
                           quadrature + 2|D| for a triplet; a rough powder-spectrum width, not a simulation
  instantaneous diffusion  1/T_ID = (pi mu0 g^2 mu_B^2 / (9 sqrt(3) hbar)) C <sin^2(theta2/2)>
                           Salikhov, Dzuba & Raitsimring, J. Magn. Reson. 42, 255 (1981),
                           doi 10.1016/0022-2364(81)90216-x; full excitation assumed (upper bound)
  singlet-triplet gap      E(S) - E(T) = 2J for H = -2J S1.S2
"""
from __future__ import annotations

import numpy as np

from . import accuracy, units

BANDS = (("X", 9.5), ("Q", 34.0), ("W", 94.0))         # GHz, typical commercial bands
HBAR = units.H_PLANCK / (2 * np.pi)
MU0 = 4e-7 * np.pi * 1.00000000055
K_ID = np.pi * MU0 * (units.G_E * units.MU_B) ** 2 / (9 * np.sqrt(3) * HBAR)   # m^3/s, g = g_e
CM_TO_K = 1.438776877                                     # second radiation constant, cm K
SPIN_I = {"1H": 0.5, "2H": 1.0, "14N": 1.0, "19F": 0.5, "31P": 0.5, "11B": 1.5}
LARMOR_MHZ_PER_T = {"1H": 42.577, "2H": 6.536, "14N": 3.077, "19F": 40.078, "31P": 17.235, "11B": 13.663}


def field_mT(nu_ghz: float, g: float) -> float:
    return units.H_PLANCK * nu_ghz * 1e9 / (g * units.MU_B) * 1e3


def max_concentration_uM(T2_us: float, factor: float = 5.0) -> float:
    """Spin concentration at which instantaneous diffusion alone gives T_ID = factor * T2."""
    C = 1.0 / (factor * T2_us * 1e-6 * K_ID)          # spins per m^3
    return C / units.N_A / 1e3 * 1e6                   # mol/L -> umol/L


def triplet_population(J_cm: float, T_K: float) -> float:
    """Thermal population of the triplet for H = -2J S1.S2 (zero-field and Zeeman splitting neglected)."""
    x = float(np.exp(-2 * abs(J_cm) * CM_TO_K / T_K)) if T_K > 0 else 0.0
    return 3 / (3 + x) if J_cm > 0 else 3 * x / (1 + 3 * x)


def sheet(p) -> str:
    """Markdown 'experiment planning' section for a Pipeline `p` whose steps have run."""
    from . import solvents as solv
    out = ["## Before you go to the spectrometer", "",
           "Derived from the computed parameters above; error bars from our benchmarks. "
           "Where the pipeline has no number, the last table says what to measure.", ""]
    k = p.kind()
    S = 0.5 * (p.spec.multiplicity - 1)
    g = p._cached("g")
    g_iso = g["g_iso"] if g else units.G_E
    g_pr = g["principal"] if g else [units.G_E] * 3
    hf = p._cached("hyperfine")
    z = p._cached("zfs")
    ex = p.usable_exchange()
    T = p.cond.T_K

    # ---- where the line is, how wide, which band ------------------------------------------
    hyp = 0.0
    if hf:     # resolved couplings (> 5 MHz) add linearly; the many small ones only broaden, so add in quadrature
        big = [2 * SPIN_I[r["isotope"]] * r["A_max_abs"] for r in hf["nuclei"]
               if r["isotope"] in SPIN_I and r["A_max_abs"] > 5.0]
        small = [2 * SPIN_I[r["isotope"]] * r["A_max_abs"] for r in hf["nuclei"]
                 if r["isotope"] in SPIN_I and r["A_max_abs"] <= 5.0]
        hyp = sum(big) + float(np.sqrt(np.sum(np.square(small))))
        # for a biradical these are already the S = 1 couplings (half the one-radical values), summed over both
    zfs_w = 2 * abs(z["D_ghz"]) * 1e3 if (z and k == "biradical") else 0.0
    out += ["### Where the signal is", "",
            "| Band | ν (GHz) | Field at g_iso (mT) | g-anisotropy spread (MHz) | Hyperfine extent (MHz) | "
            "Fine-structure extent 2|D| (MHz) | Total width (MHz) | Thermal polarisation at "
            f"{T:g} K |", "|---|---|---|---|---|---|---|---|"]
    widths = {}
    for b, nu in BANDS:
        B = field_mT(nu, g_iso) * 1e-3
        gspan = (max(g_pr) - min(g_pr)) * units.MU_B * B / units.H_PLANCK / 1e6
        tot = gspan + hyp + zfs_w
        widths[b] = tot
        pol = np.tanh(units.H_PLANCK * nu * 1e9 / (2 * units.K_B * T))
        out.append(f"| {b} | {nu:g} | {B * 1e3:.1f} | {gspan:.0f} | {hyp:.0f} | {zfs_w:.0f} | {tot:.0f} | {pol:.3f} |")
    tp = p.cond.t_pi_ns
    cover = min(1.0, (1e3 / tp) / max(widths["X"], 1e-9))
    out += ["", f"- A {tp:g} ns π pulse excites roughly {1e3 / tp:.0f} MHz: about {100 * cover:.0f} % of the "
            f"X-band spectrum{' (full spectrum)' if cover >= 1 else ''}."]
    if not g:
        out.append("- g was not computed (screening level): the g-anisotropy column uses g = g_e and is zero.")
    if g:
        out.append(f"- g anisotropy resolves from the hyperfine when the g spread exceeds the hyperfine extent: "
                   + ", ".join(f"{b} {'yes' if (max(g_pr) - min(g_pr)) * units.MU_B * field_mT(nu, g_iso) * 1e-3 / units.H_PLANCK / 1e6 > hyp else 'no'}"
                               for b, nu in BANDS) + ".")
    if hf:
        larmor = ", ".join(f"{iso} {LARMOR_MHZ_PER_T[iso] * field_mT(9.5, g_iso) * 1e-3:.1f} MHz"
                           for iso in sorted({r['isotope'] for r in hf['nuclei'] if r['isotope'] in LARMOR_MHZ_PER_T}))
        out.append(f"- Nuclear Larmor frequencies at X band (ESEEM/ENDOR positions): {larmor}.")

    # ---- spin state -------------------------------------------------------------------------
    mr = p.usable_nevpt2() if k == "biradical" else None
    if mr:
        ex = dict(ex or {}, J_cm=mr["J_NEVPT2_cm"])
    if k == "biradical" and ex:
        acc = accuracy.get("J/CASSCF-NEVPT2" if mr else "J/BS-B3LYP")
        J = ex["J_cm"]; lo, hi = acc.interval(J)
        if abs(J) < accuracy.J_FLOOR_CM and not mr:
            fl = accuracy.J_FLOOR_CM
            out += ["", "### Spin state", "",
                    f"- |J| is below what broken-symmetry DFT resolves (< {fl:.4f} cm⁻¹ = "
                    f"{units.convert(fl, 'cm-1', 'GHz') * 1e3:.0f} MHz; computed {J:.1e} cm⁻¹, sign unknown). "
                    f"The singlet–triplet gap is below {2 * fl * CM_TO_K * 1e3:.0f} mK"
                    + (f", so at {T:g} K all four spin states are equally populated." if T > 20 * 2 * fl * CM_TO_K
                       else "."),
                    "- Measure J from the fluid-solution EPR spectrum (extra lines when J is comparable to the "
                    "¹⁴N hyperfine) or from multifrequency powder spectra; DEER/PELDOR gives the dipolar part."]
            ex = None
    if k == "biradical" and ex:
        gap_K = 2 * abs(J) * CM_TO_K
        gaps = sorted(2 * abs(j) * CM_TO_K for j in (lo, hi))

        p_triplet = lambda j: triplet_population(j, T)
        out += ["", "### Spin state", "",
                f"- J = {J:.2f} cm⁻¹ (H = −2J S1·S2; benchmark interval {lo:.2f} to {hi:.2f}). "
                f"Singlet–triplet gap 2|J| = {2 * abs(J):.2f} cm⁻¹ = {gap_K:.1f} K "
                f"(interval {gaps[0]:.1f}–{gaps[1]:.1f} K); {'triplet' if J > 0 else 'singlet'} ground state"
                + (" if the sign is right (the interval includes 0)." if lo < 0 < hi else ". ")
                + ("Method: CASSCF/NEVPT2 on the radical π orbitals; on three benchmarks the measured J was "
                   "0–4 cm⁻¹ (×0.79–1.5) more positive than computed."
                   + (f" BS-DFT B3LYP gave {p.usable_exchange()['J_cm']:.2f} cm⁻¹." if p.usable_exchange() else "")
                   if mr else "B3LYP over-estimated |J| on all three benchmarks, by x3–3.7 for weakly coupled pairs, "
                   "so the true gap is most likely near the low end.")]
        pT = p_triplet(J); pr = sorted(p_triplet(j) for j in (lo, hi))
        pct = lambda v: f"{100 * v:.0f}" if v >= 0.1 else f"{100 * v:.2g}"
        rng = f" ({pct(pr[0])}–{pct(pr[1])} % over the J interval)"
        if J > 0:
            out.append(f"- At {T:g} K the triplet holds {100 * pT:.0f} % of the molecules{rng}.")
        else:
            out.append(f"- At {T:g} K only {100 * pT:.2g} % of the molecules are in the triplet{rng}"
                       + (": the triplet EPR signal will be very weak. Measure nearer "
                          f"{gaps[0]:.0f}–{gaps[1]:.0f} K, or choose a ferromagnetically coupled analogue."
                          if pr[1] < 0.1 else "."))
        if z:
            out.append(f"- D = {z['D_ghz'] * 1e3:.0f} MHz ({abs(z['D_ghz']) / 29.9792458:.4f} cm⁻¹): look for the "
                       "outer triplet turning points 2|D| apart and the weak half-field (Δm_s = 2) line near "
                       f"{field_mT(9.5, g_iso) / 2:.0f} mT at X band. Its intensity vs T tracks the triplet population "
                       "and so checks the sign and size of J.")

    # ---- coherence: deuteration, solvent, concentration -------------------------------------
    var = p._cached("t2_variants")
    nme = p.profile().methyl_groups()
    if var and var.get("rows"):
        out += ["", "### Coherence: what deuteration buys", "",
                "Hahn-echo T2 from the nuclear-spin bath (low-temperature limit). Each interval comes from the "
                "benchmark for that regime: protonated glass, deuterated glass, or deuterated glass with "
                "protonated methyls on the molecule (Accuracy table).", "",
                "| Solvent | Molecule | T2 (µs) | interval (µs) | Max. spin concentration (µM) for T_ID ≥ 5·T2 |",
                "|---|---|---|---|---|"]
        ivals = {}
        for r in var["rows"]:
            if not r["T2_us"]:
                continue
            t2 = r["T2_us"]
            acc = accuracy.get(accuracy.t2_key(solv.proton_conc(r["solvent"]), nme > 0 and not r["mol_deuterated"]))
            ivals[(r["solvent"], r["mol_deuterated"])] = (t2 * acc.lo, t2 * acc.hi)
            out.append(f"| {solv.describe(r['solvent'])} | {'deuterated' if r['mol_deuterated'] else 'protonated'} | "
                       f"{t2:.2f} | {t2 * acc.lo:.2f}–{t2 * acc.hi:.2f} | {max_concentration_uM(t2 * acc.hi):.0f} |")
        out.append("")
        rows = {(r["solvent"], r["mol_deuterated"]): r["T2_us"] for r in var["rows"] if r["T2_us"]}
        sv = list(dict.fromkeys(r["solvent"] for r in var["rows"]))

        def gain(a, b):
            """CCE gain b/a and the range allowed by the two rows' benchmark intervals (conservative)."""
            ia, ib = ivals[a], ivals[b]
            return rows[b] / rows[a], ib[0] / ia[1], ib[1] / ia[0]

        if len(sv) == 2 and (sv[0], False) in rows and (sv[1], False) in rows:
            g, glo, ghi = gain((sv[0], False), (sv[1], False))
            msg = f"- Deuterating the solvent alone: ×{g:.1f} from CCE; ×{glo:.1f}–{ghi:.1f} allowing for the benchmark errors."
            if (sv[1], True) in rows:
                g, glo, ghi = gain((sv[1], False), (sv[1], True))
                verdict = ("worth a deuterated synthesis" if glo > 1.5 else
                           "a deuterated synthesis is probably not worth it" if ghi < 1.5 else
                           "uncertain: worth testing if a deuterated batch is cheap")
                msg += (f" Deuterating the molecule as well: a further ×{g:.1f} from CCE, ×{glo:.1f}–{ghi:.1f} "
                        f"allowing for the benchmark errors: {verdict}.")
                if nme and g < glo:
                    msg += (" The benchmarks put the real gain above the CCE value because CCE misses what the "
                            "protonated methyls do in a deuterated glass.")
            out.append(msg)
        out.append("- Above the concentration in the last column, instantaneous diffusion shortens the measured "
                   "echo decay (Salikhov et al. 1981, full excitation: an upper bound on the effect). "
                   "Measure T2 at two concentrations to check.")
    if nme:
        out.append(f"- {nme} methyl group(s): methyl dynamics are not modelled. In a deuterated glass the measured "
                   "T2 of a methyl-bearing nitroxide was 2–6× shorter than predicted (Bahrenberg 2021 benchmark), so "
                   "expect the solvent-deuteration gain to be much smaller than the table says unless the methyls "
                   "are deuterated too. Measure T2 vs temperature; replacing methyls (e.g. spirocyclohexyl) or "
                   "deuterating them is the usual cure.")
    es = p._cached("eseem")
    if es and es.get("runs"):
        d = {r["band"]: r["depth_mean"] for r in es["runs"]}
        best = min(d, key=d.get)
        out.append(f"- ¹⁴N echo modulation depth: " + ", ".join(f"{b} {v:.2f}" for b, v in d.items())
                   + f". Prefer {best} band for clean echo decays"
                   + (" — but every band is deeply modulated: use hyperfine-selective pulses." if d[best] > 0.5 else "."))

    # ---- what we could not compute ----------------------------------------------------------
    from .applicability import assess
    a = assess(p.profile())
    out += ["", "### What to measure to confirm or replace each prediction", "",
            "Not-computed and approximate entries first: those are where a measurement saves the most guessing.", "",
            "| Quantity | Status | Why it matters | How to get it |", "|---|---|---|---|"]
    order = {"not_computed": 0, "approximate": 1, "computed": 2}
    for c in sorted(a["checks"], key=lambda c: order.get(c.status, 3)):
        if c.status != "n/a" and c.measure:
            out.append(f"| {c.observable} | {c.status} | {c.needed_for} | {c.measure} |")
    for n in p.spec.notes:
        out.append(f"| conformers | approximate | hyperfine, J | {n} Compute the others, or measure in a rigid matrix. |")
    return "\n".join(out)
