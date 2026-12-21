#!/bin/sh
# Finish the BTurea screen from its saved steps. Exchange and the g/hyperfine/ZFS steps do not depend on
# each other, so they run side by side; the full script then picks up both from cache.
cd "$(dirname "$0")/.." || exit 1
export OMP_NUM_THREADS=2
PY=".venv/bin/python -W ignore"
step() { $PY -c "
import sys; sys.path.insert(0, 'scripts')
from screen_bturea import OUT, SMILES
from msq.pipeline import Conditions, MoleculeSpec, Pipeline
p = Pipeline(MoleculeSpec.from_smiles('BTurea', SMILES), Conditions(B_T=0.34, T_K=20.0, solvent='H'),
             outdir=OUT / 'screen', bs_stability=False)
for s in sys.argv[1:]: getattr(p, s)()
" "$@"; }
step exchange > results/bturea/nohup_exchange.out 2>&1 & a=$!
step hyperfine zfs g > results/bturea/nohup_g.out 2>&1 & b=$!
wait $a && wait $b && $PY scripts/screen_bturea.py >> results/bturea/nohup.out 2>&1
