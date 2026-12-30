#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
date -u
time taskset -c "$1" python -Bu -m prospect.bank 1 0 >prospect/fine0.log 2>&1 &
p=$!
time taskset -c "$2" python -Bu -m prospect.bank 1 1 >prospect/fine1.log 2>&1 &
q=$!
wait "$p"
wait "$q"
date -u
