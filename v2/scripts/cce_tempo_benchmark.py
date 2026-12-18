"""CCE Hahn-echo benchmark: d18-TEMPO in 1:1 water:glycerol (Canarie 2020; Jahn 2022).

    .venv/bin/python scripts/cce_tempo_benchmark.py [quick]

Model: electron spin at the origin, solvent protons placed at random at the measured
proton concentration in a shell r_min..r_max (no MD).  d18-TEMPO deuterons are
neglected.  Q band, B = 1.2 T.  Several random baths are averaged.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

from msq.decoherence.cce import hahn_echo, _fit
from msq.decoherence.solvent import PROTONS_GLYCEROL_WATER_M, random_shell

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/cce"
OUT.mkdir(parents=True, exist_ok=True)
quick = "quick" in sys.argv


def run(c, r_min, r_max, r_dip, order, seeds, t, c_D=0.0):
    """c: 1H concentration (M); c_D: 2H concentration (M) replacing the removed protons."""
    Ls = []
    t0 = time.time()
    for s in seeds:
        xyz = random_shell(c, r_min, r_max, seed=s)
        iso = ["1H"] * len(xyz)
        if c_D > 0:
            xd = random_shell(c_D, r_min, r_max, seed=1000 + s)
            xyz = np.vstack([xyz, xd]); iso += ["2H"] * len(xd)
        res = hahn_echo(xyz, iso, 1.2, t, order=order, r_bath=r_max, r_dipole=r_dip)
        Ls.append(np.abs(res.coherence))
    L = np.mean(Ls, axis=0)
    T2, n = _fit(t, L)
    out = dict(c_M=c, c_D_M=c_D, r_min=r_min, r_max=r_max, r_dipole=r_dip, order=order, n_seeds=len(seeds),
               n_protons=len(xyz), T2_us=T2, stretch=n, seconds=time.time() - t0, t_us=t.tolist(), L=L.tolist())
    print(f"c={c:6.1f} M cD={c_D:5.1f} r_min={r_min} r_max={r_max} r_dip={r_dip} order={order} seeds={len(seeds)} "
          f"N~{len(xyz)}  T2={T2 and round(T2,2)} us  n={n and round(n,2)}  {out['seconds']:.0f}s", flush=True)
    return out


if __name__ == "__main__":
    t = np.linspace(0, 12, 49)
    if "part2" in sys.argv:
        res2 = []
        c0 = PROTONS_GLYCEROL_WATER_M
        res2.append(run(c0, 4.0, 25, 6, 2, [0, 1, 2], t))          # bath-size convergence
        res2.append(run(c0, 4.0, 12, 6, 2, [0, 1, 2], t))          # order check, small bath
        res2.append(run(c0, 4.0, 12, 6, 3, [0, 1, 2], t))
        for c in (50.0, 20.0, 10.0, 5.0):                           # Jahn 2022: H replaced by D
            tt = np.linspace(0, 12 * (c0 / c) ** 0.65, 49)
            res2.append(run(c, 4.0, 20, 6 * (c0 / c) ** (1 / 3), 2, [0, 1, 2], tt, c_D=c0 - c))
        (OUT / "tempo_benchmark_part2.json").write_text(json.dumps(res2, indent=1))
        print("done"); sys.exit()
    if quick:
        run(PROTONS_GLYCEROL_WATER_M, 4.0, 12.0, 6.0, 2, [0], t)
        sys.exit()
    results = []
    c0 = PROTONS_GLYCEROL_WATER_M
    # convergence at natural abundance
    for r_max, r_dip in [(15, 6), (20, 6), (20, 8)]:
        results.append(run(c0, 4.0, r_max, r_dip, 2, [0, 1, 2], t))
    # exclusion-radius sensitivity
    for r_min in (3.5, 5.0):
        results.append(run(c0, r_min, 20, 6, 2, [0, 1, 2], t))
    # proton-concentration scaling (Jahn 2022): longer times at lower c
    for c in (50.0, 20.0, 10.0):
        tt = np.linspace(0, 12 * (c0 / c) ** 0.65, 49)
        results.append(run(c, 4.0, 20, 6 * (c0 / c) ** (1 / 3), 2, [0, 1, 2], tt))
    (OUT / "tempo_benchmark.json").write_text(json.dumps(results, indent=1))
    print("done")
