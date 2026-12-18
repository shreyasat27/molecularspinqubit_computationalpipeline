"""Fig. 10: predicted vs measured T2 for the three published series (results/ranking/ranking.json).

    .venv/bin/python scripts/fig10_t2_prediction.py
"""
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from msq import plotstyle

ROOT = Path(__file__).resolve().parents[1]
rows = json.loads((ROOT / "results/ranking/ranking.json").read_text())["rows"]
plotstyle.apply()
fig, ax = plt.subplots(figsize=(4.6, 5.0))
lim = (1.5, 150)
ax.plot(lim, lim, color=plotstyle.TEXT2, lw=1)
for f in (2, 0.5):
    ax.plot(lim, [v * f for v in lim], color=plotstyle.TEXT2, lw=0.8, ls=":")
ax.text(95, 40, "×0.5", color=plotstyle.TEXT2, fontsize=8)
ax.text(45, 105, "×2", color=plotstyle.TEXT2, fontsize=8)

can = [r for r in rows if r["set"] == "Canarie 2020"]
bah = [r for r in rows if r["set"] == "Bahrenberg 2021"]
jahn = [r for r in rows if r["set"] == "Jahn 2022"]
c0, c1, c2 = plotstyle.SERIES
ax.scatter([r["T2_meas"] for r in can], [r["T2_pred"] for r in can], s=46, marker="o", color=c0,
           edgecolor="white", lw=1.0, zorder=4, label="TEMPO, d18-TEMPO (Canarie 2020)")
# Jahn: measured side is their fitted law 93 µs·[1H/M]^-0.65, not single data points
for r in jahn:
    c = float(re.search(r"=([\d.]+) M", r["case"]).group(1)); r["fit"] = 93.0 * c ** -0.65; r["c"] = c
ax.plot([r["fit"] for r in jahn], [r["T2_pred"] for r in jahn], marker="s", ms=10, color=c1, mfc="white",
        mew=1.8, lw=1.2, zorder=3, label="d18-TEMPO vs [¹H] (Jahn 2022 fitted law)")
for r in jahn:
    ax.annotate(f"{r['c']:g} M", (r["fit"], r["T2_pred"]), xytext=(8, -16) if r["c"] > 100 else (6, -12), textcoords="offset points",
                fontsize=7, color=plotstyle.TEXT2)
ax.plot([r["T2_meas"] for r in bah], [r["T2_pred"] for r in bah], marker="^", ms=8, color=c2, mec="white",
        mew=1.2, lw=1.2, zorder=3, label="maleimido-PROXYL vs % ¹H (Bahrenberg 2021)")
for r in bah:
    pct = re.search(r"(\d+) %", r["case"]).group(1)
    ax.annotate(f"{pct} %", (r["T2_meas"], r["T2_pred"]), xytext=(-26, 2), textcoords="offset points",
                fontsize=7, color=plotstyle.TEXT2)
ax.set(xscale="log", yscale="log", xlim=lim, ylim=lim, xlabel="measured $T_M$ (µs)", ylabel="predicted $T_2$ (µs)")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), fontsize=7, frameon=False)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(ROOT / f"figures/fig10_t2_prediction.{ext}", dpi=200)
print("written figures/fig10_t2_prediction.{pdf,png}")
