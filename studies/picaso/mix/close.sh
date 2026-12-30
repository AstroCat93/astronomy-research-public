#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
date -u
time python -Bu -m mix.measure smc
date -u
time python -Bu -m mix.measure quad
date -u
time python -Bu -m mix.interpret
time python -Bu -m mix.validate
time python -Bu -m mix.audit --collect
date -u
