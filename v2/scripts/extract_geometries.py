"""Write all diradical geometries from the IJQC 2015 SI to data/<label>/<level>.xyz."""
from pathlib import Path
from msq.supplement import read_geometries

ROOT = Path(__file__).resolve().parents[1]
SI = ROOT / "sources/papers/qua24981-sup-0001-suppinfo.doc"
for g in read_geometries(SI):
    d = ROOT / "data" / g.label.replace("(", "").replace(")", "")
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{g.level}.xyz").write_text(g.xyz())
    print(g.label, g.level, len(g.symbols), g.formula)
