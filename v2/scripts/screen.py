"""Screen an organic radical qubit candidate and plan its EPR experiments.

    OMP_NUM_THREADS=4 .venv/bin/python scripts/screen.py NAME INPUT [options]

INPUT is a SMILES string (radical centres as in RDKit, e.g. TEMPO 'CC1(C)CCCC(C)(C)N1[O]'),
or a .xyz / .mol / .sdf file.  SMILES geometries are built with RDKit and optimised by DFT
(the `opt` step); .xyz/.mol/.sdf geometries are used as given (pass --opt to optimise).

Options:
    --plan               only print what the molecule needs, what can be computed and the cost
    --mult M             spin multiplicity (default: from the SMILES radicals, or 2 for odd-electron files)
    --charge Q           molecular charge (default: from the SMILES/mol file, else 0)
    --B TESLA            operating field (default 0.34, X band)
    --T KELVIN           temperature (default 4)
    --solvent S          H | D (1:1 water:glycerol, 1H / 2H), none, or one of
                         water_glycerol, toluene, ethanol, 2-MeTHF, THF, o-terphenyl, DCM; append -d for deuterated
    --level full|screen  screen skips g and 14N ESEEM (faster)
    --sites "0,1;5,6"    atom indices (0-based) of the two radical-centre cores, if not found automatically
    --opt                optimise a file geometry with DFT before the other steps

Results and the report (with a 'Before you go to the spectrometer' section) go to
results/screen/NAME/.  Steps are cached: rerunning continues where it stopped.
"""
import argparse
from pathlib import Path

from msq.pipeline import Conditions, MoleculeSpec, Pipeline

ap = argparse.ArgumentParser()
ap.add_argument("name"); ap.add_argument("input")
ap.add_argument("--plan", action="store_true")
ap.add_argument("--mult", type=int, default=None)
ap.add_argument("--charge", type=int, default=None)
ap.add_argument("--B", type=float, default=0.34)
ap.add_argument("--T", type=float, default=4.0)
ap.add_argument("--solvent", default="H")
ap.add_argument("--level", default="full", choices=["full", "screen"])
ap.add_argument("--sites", default=None)
ap.add_argument("--opt", action="store_true")
a = ap.parse_args()
sites = [[int(i) for i in s.split(",")] for s in a.sites.split(";")] if a.sites else None
if Path(a.input).is_file():
    spec = MoleculeSpec.from_file(a.name, a.input, a.mult, a.charge, core_sites=sites)
    spec.needs_opt = a.opt
else:
    spec = MoleculeSpec.from_smiles(a.name, a.input, a.mult, a.charge, core_sites=sites)
p = Pipeline(spec, Conditions(B_T=a.B, T_K=a.T, solvent=a.solvent), level=a.level)
print(p.plan())
if not a.plan:
    print(p.run())
