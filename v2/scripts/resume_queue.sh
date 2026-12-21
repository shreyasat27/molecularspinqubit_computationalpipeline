#!/bin/sh
# Resume the overnight queue after a shutdown (added 18 Dec 2026).
# M06-2X J: biverdazyl is done and skipped; para restarts from its saved checkpoints; then meta.
# Then the BTurea screen. Logs: results/functional_test/nohup.out, results/bturea/nohup.out
cd "$(dirname "$0")/.." || exit 1
nohup sh -c 'OMP_NUM_THREADS=4 .venv/bin/python -W ignore scripts/run_J_functional.py M06-2X 4 >> results/functional_test/nohup.out 2>&1;
             OMP_NUM_THREADS=4 .venv/bin/python -W ignore scripts/screen_bturea.py > results/bturea/nohup.out 2>&1' > /dev/null 2>&1 &
echo "queue started, pid $!"
