"""Build the website: the page, the example results, and the msq files it runs in the browser.

    python scripts/build_site.py [OUTPUT_FOLDER]        (default: build/site)

The site is static. Try it locally with:  python -m http.server -d build/site 8000
"""
import json
import sys
from pathlib import Path

from msq.quick import evaluate, markdown

ROOT = Path(__file__).resolve().parents[1]
CORE = ["units", "params", "hamiltonian", "spectrum", "encoding", "dynamics", "accuracy", "experiment", "scorecard", "quick"]
PRESETS = [
    dict(label="TEMPO (measured values)",
         note="g and hyperfine: Gurgenidze 2025, Table 1. T2: Canarie 2020, Fig. 3 (water–glycerol glass, 20 K, 1.2 T).",
         values=dict(kind="one", name="TEMPO", g=2.0061, A_MHz=98.1, T2_us=4.33, B_T=1.2, T_K=20, t_pi_ns=16)),
    dict(label="BTurea biradical (measured values)",
         note="J, D and distance: Hu 2008, Tables I and II. g and the ¹⁵N hyperfine are the TEMPO values that paper used. No T2 was reported.",
         values=dict(kind="two", name="BTurea", g=2.0057, A_MHz=144.3, J=-20.5, J_pm=1.4, J_unit="MHz", J_conv="-2J",
                     D_MHz=-52.8, D_MHz_pm=2.9, B_T=0.34, T_K=77, t_pi_ns=16)),
    dict(label="Diradical 1(c) (our computed values)",
         note="Computed by this pipeline, not measured. Ranges are lopsided in the full report; here they are rounded to a symmetric ±. The full report also finds strong ¹⁴N echo modulation, which this page leaves out.",
         values=dict(kind="two", name="Diradical 1(c)", g=2.006, g_pm=0.003, g2=2.006, A_MHz=30.7, A_MHz_pm=3.4, J=6.4,
                     J_pm=4.0, J_unit="cm-1", J_conv="-2J", D_MHz=-545, D_MHz_pm=164, E_MHz=35, T2_us=4.5, T2_us_pm=1.9,
                     B_T=0.34, T_K=4, t_pi_ns=16)),
]


def core_files() -> dict[str, str]:
    return {"__init__.py": "", **{f"{m}.py": (ROOT / f"src/msq/{m}.py").read_text() for m in CORE}}


def build(out: Path):
    out.mkdir(parents=True, exist_ok=True)
    data = []
    for p in PRESETS:
        r = evaluate(p["values"])
        data.append({**p, "result": dict(r=r, md=markdown(r))})
    page = (ROOT / "site/index.html").read_text()
    blob = json.dumps(data, ensure_ascii=False, allow_nan=False).replace("<", "\\u003c")
    (out / "index.html").write_text(page.replace("/*DATA*/", blob))
    (out / "msq_core.json").write_text(json.dumps(core_files(), ensure_ascii=False))
    (out / ".nojekyll").write_text("")


if __name__ == "__main__":
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "build/site"
    build(target)
    print(f"site written to {target}")
