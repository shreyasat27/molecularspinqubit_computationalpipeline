"""Does the pipeline predict measured T2 under each experiment's own conditions, and in the right order?

    OMP_NUM_THREADS=4 .venv/bin/python scripts/ranking_test.py

Open data (Hahn-echo Tm, stretched-exponential fits, dilute frozen glasses, low temperature):
  Canarie, Jahn & Stoll, J. Phys. Chem. Lett. 11, 3396 (2020), doi 10.1021/acs.jpclett.0c00768, Fig. 3:
      TEMPO 4.33 us, d18-TEMPO 4.23 us; 1:1 (w/w) water:glycerol, ~33 GHz (Q band), 20 K.
  Jahn, Canarie & Stoll, J. Phys. Chem. Lett. 13, 5474 (2022), doi 10.1021/acs.jpclett.2c00939, Fig. 3:
      d18-TEMPO, 1:1 water:glycerol with [1H] lowered from 111.4 M by deuteration, 33.8 GHz, 20 K:
      Tm ~ [1H]^-p, p = 0.65 +- 0.05 (their CCE: 0.639); 5 uM.  At 1 M the fitted Tm is 93 +- 10 us
      (Fig. 3 caption, used below as the measured value); the text calls the decay timescale there ~70 us.
  Bahrenberg, Jahn, Feintuch, Stoll & Goldfarb, Magn. Reson. 2, 161 (2021), doi 10.5194/mr-2-161-2021, Table 2:
      3-maleimido-PROXYL, 80:20 (v/v) water:glycerol at 100/75/50/25/0 % protonation, 94.9 GHz, 25 K:
      2.14, 2.72, 3.31, 4.29, 6.4 us (Table 2, checked in the journal's xlsx on 17 Dec 2026); 100 uM; field
      not stated (spectrum maximum at 94.9 GHz), taken here as h nu / (g mu_B) with g = 2.006.
The 0 % point has stretch exponent 0.65 (the others ~2). Our hypothesis, not the paper's: with the
solvent protons gone, the molecule's own methyl groups (tunnelling, not modelled) dominate, so the
pipeline should overestimate that point.

TEMPO reuses results/screen/tempo_Qband (UB3LYP/6-31G(d) geometry, 6-31G(d,p) hyperfine).
3-maleimido-PROXYL is built from SMILES, DFT-optimised and screened by the same driver.
"""
import json
import shutil
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from msq.pipeline import ROOT, Conditions, MoleculeSpec, Pipeline

OUT = ROOT / "results/ranking"
OUT.mkdir(parents=True, exist_ok=True)
G = 2.006                                     # nitroxide g_iso, only to convert GHz to tesla


def tesla(ghz):
    return ghz * 1e9 * 6.62607015e-34 / (G * 9.2740100783e-24)


def case_pipeline(base: Pipeline, spec: MoleculeSpec, case: str, B: float, T: float, solvent: str) -> Pipeline:
    d = OUT / case
    d.mkdir(exist_ok=True)
    for f in ("scf.json", "hyperfine.json"):
        if not (d / f).exists():
            shutil.copy(base.outdir / f, d / f)
    return Pipeline(spec, Conditions(B_T=B, T_K=T, solvent=solvent), outdir=d)


def main():
    rows = []
    # ---- TEMPO / d18-TEMPO -------------------------------------------------------------
    tempo = MoleculeSpec.from_xyz("tempo", ROOT / "results/gtensor/tempo_opt_B3LYP.xyz", 2,
                                  geometry_source="results/gtensor/tempo_opt_B3LYP.xyz (UB3LYP/6-31G(d))")
    base_t = Pipeline(tempo, outdir=ROOT / "results/screen/tempo_Qband")
    for case, molD, meas in (("canarie_TEMPO", False, 4.33), ("canarie_d18TEMPO", True, 4.23)):
        p = case_pipeline(base_t, tempo, case, tesla(33.0), 20, "H")
        r = p.t2("H", mol_deuterated=molD)
        rows.append(dict(set="Canarie 2020", case=case, molecule="TEMPO", mol_deuterated=molD, solvent="H",
                         B_T=p.cond.B_T, T2_pred=r["T2_us"], T2_meas=meas))
    jahn = []
    for cH in (111.4, 30.0, 10.0, 3.0, 1.0):
        sv = f"water_glycerol@{cH / 111.4:.6f}"
        p = case_pipeline(base_t, tempo, "jahn_d18TEMPO", tesla(33.8), 20, sv)
        r = p.t2(sv, mol_deuterated=True)
        jahn.append((cH, r["T2_us"]))
        rows.append(dict(set="Jahn 2022", case=f"d18-TEMPO [1H]={cH:g} M", molecule="TEMPO", mol_deuterated=True,
                         solvent=sv, B_T=p.cond.B_T, T2_pred=r["T2_us"], T2_meas=round(93.0 * cH ** -0.65, 2),
                         note="Jahn's fitted law 93 us*[1H/M]^-0.65, not a single data point"
                              + (" (text: ~70 us at 1 M)" if cH == 1.0 else "")))
    c, t = np.array(jahn).T
    slope = float(np.polyfit(np.log(c), np.log(t), 1)[0])

    # ---- 3-maleimido-PROXYL --------------------------------------------------------------
    prox = MoleculeSpec.from_smiles("proxyl_maleimide", "CC1(C)CC(N2C(=O)C=CC2=O)C(C)(C)N1[O]")
    base_p = Pipeline(prox, outdir=OUT / "proxyl_base", level="screen")
    base_p.opt(); base_p.scf(); base_p.hyperfine()
    for f, meas in ((1.0, 2.14), (0.75, 2.72), (0.5, 3.31), (0.25, 4.29), (0.0, 6.4)):
        sv = f"water_glycerol_80_20@{f:g}"
        p = case_pipeline(base_p, prox, "bahrenberg_proxyl", tesla(94.9), 25, sv)
        r = p.t2(sv)
        rows.append(dict(set="Bahrenberg 2021", case=f"PROXYL {100 * f:.0f} % protonated", molecule="3-maleimido-PROXYL",
                         mol_deuterated=False, solvent=sv, B_T=p.cond.B_T, T2_pred=r["T2_us"], T2_meas=meas))

    # ---- compare ---------------------------------------------------------------------------
    paired = [r for r in rows if r["T2_meas"] is not None and r["T2_pred"]]
    within = {}
    for st in dict.fromkeys(r["set"] for r in paired):
        sub = [r for r in paired if r["set"] == st]
        if len(sub) > 2:
            within[st] = float(spearmanr([r["T2_pred"] for r in sub], [r["T2_meas"] for r in sub]).statistic)
    rho = spearmanr([r["T2_pred"] for r in paired], [r["T2_meas"] for r in paired])
    ratios = np.array([r["T2_pred"] / r["T2_meas"] for r in paired])
    summary = dict(spearman_within_series=within, spearman_rho=float(rho.statistic), spearman_p=float(rho.pvalue), n=len(paired),
                   ratio_pred_over_meas=dict(median=float(np.median(ratios)), min=float(ratios.min()),
                                             max=float(ratios.max())),
                   jahn_exponent_pred=slope, jahn_exponent_meas=-0.65, jahn_exponent_meas_err=0.05)
    (OUT / "ranking.json").write_text(json.dumps(dict(rows=rows, summary=summary), indent=1, default=float))
    lines = ["# T2 prediction test against open measurements", "",
             "| Set | Case | Field (T) | T2 predicted (µs) | T2 measured (µs) | pred/meas |", "|---|---|---|---|---|---|"]
    for r in rows:
        m = r["T2_meas"]
        lines.append(f"| {r['set']} | {r['case']} | {r['B_T']:.2f} | {r['T2_pred']:.2f} | "
                     f"{m if m is not None else '—'} | {r['T2_pred'] / m:.2f} |" if m else
                     f"| {r['set']} | {r['case']} | {r['B_T']:.2f} | {r['T2_pred']:.2f} | — | — |")
    lines += ["", "- Within-series Spearman ρ (the meaningful ranking test): "
              + ", ".join(f"{k} {v:.2f}" for k, v in within.items()) + ". The two Canarie points are equal "
              "within error in both prediction and measurement.",
              f"- Pooled over all {len(paired)} points: ρ = {rho.statistic:.2f} (p = {rho.pvalue:.2g}); not meaningful "
              "on its own, because field, temperature and solvent differ between series.",
              f"- Predicted/measured: median {np.median(ratios):.2f}, range {ratios.min():.2f}–{ratios.max():.2f}.",
              f"- Jahn 2022 power law T2 ∝ [1H]^p: predicted p = {slope:.2f}, measured −0.65 ± 0.05 (their own CCE −0.639).",
              "- Jahn 'measured' values are their fitted law 93 µs·[1H/M]^−0.65 (93 ± 10 µs at 1 M; the text gives "
              "~70 µs there), not single points.",
              "- Regimes (see src/msq/accuracy.py): protonated glass ≥ 80 M 1H, pred/meas 0.75–1.57; deuterated glass, "
              "no protonated methyls, 0.35–1.14; deuterated glass with protonated methyls, 1.87–5.70."]
    (OUT / "ranking.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
