#!/bin/bash
set -euo pipefail
a=${1:?first approved CPU}
b=${2:?second approved CPU}
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python -B -c "from prospect.meta import *;d=get('dev');assert d['per']*5488<3000. and np.max(d['error'])<1e-6"
date -u
time taskset -c "$a" python -Bu -m prospect.hold 0 >prospect/hold0.log 2>&1 &
p=$!
time taskset -c "$b" python -Bu -m prospect.hold 1 >prospect/hold1.log 2>&1 &
q=$!
wait "$p"
wait "$q"
time taskset -c "$a" python -Bu -m prospect.hold join
date -u
