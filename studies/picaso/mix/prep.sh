#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
for method in smc quad; do
    date -u
    time NUMBA_CACHE_DIR="$PWD/cache/mix-$method" python -Bu -m mix.prepare "$method"
    date -u
done
