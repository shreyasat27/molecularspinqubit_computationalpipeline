"""Command line: `msq check | values | plan | screen | compare` (also `python -m msq`)."""
from __future__ import annotations

import argparse
import csv
import importlib
import json
import os
import sys
import warnings
from pathlib import Path

EPILOG = """examples
  msq check                                              is everything installed?
  msq values --g 2.0061 --A 98.1 --T2 4.33 --B 1.2 --T 20      verdict from values you already have (seconds)
  msq plan   tempo 'CC1(C)CCCC(C)(C)N1[O]'               what can be computed, and how long it takes
  msq screen tempo 'CC1(C)CCCC(C)(C)N1[O]'               compute everything (minutes to hours)
  msq compare                                            table of all finished molecules
"""


def _molecule_args(p):
    p.add_argument("name", help="a short name; results go to a folder with this name")
    p.add_argument("input", help="SMILES in quotes (write a radical oxygen as [O]), or a .xyz / .mol / .sdf file")
    p.add_argument("--mult", type=int, help="spin multiplicity: 2 one radical, 3 biradical (default: worked out)")
    p.add_argument("--charge", type=int, help="molecular charge (default: from the input, else 0)")
    p.add_argument("--B", type=float, default=0.34, help="field in tesla (default 0.34, X band)")
    p.add_argument("--T", type=float, default=4.0, help="temperature in kelvin (default 4)")
    p.add_argument("--solvent", default="H", help="H or D (water:glycerol), toluene, ethanol, 2-MeTHF, THF, "
                                                  "o-terphenyl, DCM, none; add -d for deuterated")
    p.add_argument("--level", default="full", choices=["full", "screen"], help="screen skips g and 14N ESEEM (faster)")
    p.add_argument("--sites", help="radical-centre atoms, 0-based, e.g. '0,1;5,6' (default: found automatically)")
    p.add_argument("--nevpt2", action="store_true", help="biradicals: also compute J with CASSCF/NEVPT2 and use it "
                   "(more accurate than DFT on our benchmarks; ~30 min for 60 atoms, 8 GB RAM and ~10 GB disk)")
    p.add_argument("--opt", action="store_true", help="optimise a file geometry first (SMILES input always is)")
    p.add_argument("--out", type=Path, help="results folder (default: results/screen/NAME here, or $MSQ_RESULTS/NAME)")


def _pipeline(a):
    from .pipeline import Conditions, MoleculeSpec, Pipeline
    sites = [[int(i) for i in s.split(",")] for s in a.sites.split(";")] if a.sites else None
    if Path(a.input).is_file():
        spec = MoleculeSpec.from_file(a.name, a.input, a.mult, a.charge, core_sites=sites)
        spec.needs_opt = a.opt
    elif Path(a.input).suffix.lower() in (".xyz", ".mol", ".sdf"):
        raise ValueError(f"file not found: {a.input}")
    else:
        spec = MoleculeSpec.from_smiles(a.name, a.input, a.mult, a.charge, core_sites=sites)
    return Pipeline(spec, Conditions(B_T=a.B, T_K=a.T, solvent=a.solvent), outdir=a.out, level=a.level,
                    nevpt2=getattr(a, "nevpt2", False))


def check(_=None) -> int:
    """Report which parts of msq can run here."""
    groups = [("values, verdicts", ["numpy"], "pip install numpy"),
              ("SMILES input", ["rdkit"], "pip install rdkit"),
              ("geometry optimisation", ["pyscf", "geometric"], "pip install pyscf geometric"),
              ("J, hyperfine, D", ["pyscf", "scipy"], "pip install pyscf scipy"),
              ("g tensor, 14N ESEEM", ["pyscf.prop.gtensor", "pyscf.prop.efg"], "see the handbook, Install"),
              ("T2", ["pycce"], "pip install pycce")]
    bad = 0
    for what, mods, fix in groups:
        miss = []
        for m in mods:
            try:
                if m == "pycce":
                    from .decoherence.pycce_compat import import_pycce
                    import_pycce()
                else:
                    importlib.import_module(m)
            except Exception as e:  # noqa: BLE001 - any import failure means "not usable"
                miss.append(f"{m} ({type(e).__name__})")
        bad += bool(miss)
        print(f"{'ok     ' if not miss else 'MISSING'}  {what}" + (f": {', '.join(miss)} -> {fix}" if miss else ""))
    print("\nEverything is installed." if not bad else
          "\nThe missing parts only block the steps named above; `msq values` needs numpy alone.")
    return 1 if bad else 0


def values(a) -> int:
    from .quick import evaluate, markdown
    v = dict(kind="two" if a.J is not None else "one", name=a.name, g=a.g, g2=a.g2, A_MHz=a.A, J=a.J, J_unit=a.J_unit,
             J_conv=a.J_conv, D_MHz=a.D, R_A=a.R, E_MHz=a.E, T2_us=a.T2, T1_us=a.T1, B_T=a.B, T_K=a.T, t_pi_ns=a.pulse)
    r = evaluate(v)
    print(json.dumps(r, indent=1) if a.json else markdown(r))
    return 0


def compare(a) -> int:
    from .pipeline import results_dir
    files = sorted({f for d in (a.folders or [results_dir()]) for f in (Path(d).glob("**/summary.json"))})
    if not files:
        print("no finished molecules found (looked for summary.json)", file=sys.stderr)
        return 1
    rows = []
    for f in files:
        s = json.loads(f.read_text())
        q = s["parameters"]
        show = lambda n, k=1.0: "" if n not in q else (
            f"{q[n]['value'] * k:.3g} ({q[n]['lo'] * k:.3g} to {q[n]['hi'] * k:.3g})")
        c = s["conditions"]
        rows.append({"molecule": s["name"], "type": s["kind"], "B (T)": c["B_T"], "T (K)": c["T_K"],
                     "solvent": c["solvent"], "T2 (µs)": show("T2", 1e-3), "J (cm-1)": show("J"),
                     "D (MHz)": show("D", 1e3), "A max (MHz)": show("A_max"),
                     **{v["criterion"]: v["verdict"] for v in s["verdicts"]}})
    cols = list(dict.fromkeys(k for r in rows for k in r))
    print("| " + " | ".join(cols) + " |\n|" + "---|" * len(cols))
    for r in rows:
        print("| " + " | ".join(str(r.get(k, "")) for k in cols) + " |")
    if a.csv:
        with open(a.csv, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, cols); w.writeheader(); w.writerows(rows)
        print(f"\nwritten {a.csv}")
    return 0


def parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="msq", description="Is this organic radical worth trying as a spin qubit?",
                                 epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("check", help="see what is installed").set_defaults(fn=check)
    p = sub.add_parser("values", help="verdict from values you already have (no DFT)")
    for n, h in (("g", "g value"), ("g2", "g of the second radical"), ("A", "largest hyperfine coupling, MHz"),
                 ("J", "exchange coupling; giving it means a biradical"), ("D", "zero-field splitting D, MHz"),
                 ("R", "distance between the spins, angstrom (instead of D)"), ("E", "rhombic term E, MHz"),
                 ("T2", "coherence time, µs"), ("T1", "relaxation time, µs")):
        p.add_argument("--" + n, type=float, help=h)
    p.add_argument("--J-unit", default="cm-1", choices=["cm-1", "MHz", "GHz", "K"])
    p.add_argument("--J-conv", default="-2J", help="Hamiltonian your J belongs to: -2J (default), -J, +J, +2J; "
                                                  "write it as --J-conv=-J")
    p.add_argument("--B", type=float, default=0.34); p.add_argument("--T", type=float, default=4.0)
    p.add_argument("--pulse", type=float, default=16.0, help="free-spin pi-pulse length, ns (default 16)")
    p.add_argument("--name", default="molecule"); p.add_argument("--json", action="store_true")
    p.set_defaults(fn=values)
    p = sub.add_parser("plan", help="what can be computed for a molecule, and how long it takes")
    _molecule_args(p); p.set_defaults(fn=lambda a: print(_pipeline(a).plan()) or 0)

    def screen(a):
        pl = _pipeline(a); print(pl.plan()); print(pl.run()); return 0
    p = sub.add_parser("screen", help="compute everything and write the report")
    _molecule_args(p); p.set_defaults(fn=screen)
    p = sub.add_parser("compare", help="one table of all finished molecules")
    p.add_argument("folders", nargs="*", help="result folders (default: results/screen)")
    p.add_argument("--csv", help="also write the table to this file"); p.set_defaults(fn=compare)
    return ap


def main(argv=None) -> int:
    os.environ.setdefault("OMP_NUM_THREADS", str(min(4, os.cpu_count() or 1)))
    warnings.filterwarnings("ignore", message="Module .* (is|not) .*test")      # pyscf-properties import banners
    a = parser().parse_args(argv)
    try:
        return a.fn(a)
    except (ValueError, RuntimeError, ModuleNotFoundError) as e:
        hint = " (run `msq check` to see what is installed)" if isinstance(e, ModuleNotFoundError) else ""
        print(f"msq: {e}{hint}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
