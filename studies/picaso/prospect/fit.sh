#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
test -s prospect/further.npz && test -s prospect/initial.npz && test -s prospect/bank1_1.json && test -s prospect/bank1_0.json || exit 3
date -u
time taskset -c "$1,$2" python -Bu -m prospect.coarse >prospect/coarserun.log 2>&1 &
p=$!
time taskset -c "$3" python -Bu -m prospect.evaluate 1 >prospect/finerun.log 2>&1 &
q=$!
wait "$p"
wait "$q"
date -u
time taskset -c "$1" python -Bu -m prospect.results
time taskset -c "$1" python -Bu -m prospect.audit
date -u
