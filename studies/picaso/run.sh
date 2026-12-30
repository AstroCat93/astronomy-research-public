#!/usr/bin/env bash
# Run from a separate clean copy. The source tree contains no inputs.
set -euo pipefail
source environment.sh
cpu=$(python -c 'import os;print(min(os.sched_getaffinity(0)))')
one() { taskset -c "${CPU:-$cpu}" python -Bu "$@"; }
case "${1:-}" in
  core|all)
    one prepare.py "${2:?supply input directory}" "$1"
    ;;
  stock)
    one stock.py
    ;;
  repeat|full)
    test -s posterior/truth.npz
    if [ -d "work/paired/$1" ]; then echo 'Existing run. Use a fresh copy.' >&2; exit 2; fi
    for method in direct factor binfirst compare; do
      export NUMBA_CACHE_DIR="$PWD/cache/$1-$method"
      mkdir "$NUMBA_CACHE_DIR"
      time one compare.py "$method" "$1"
    done
    ;;
  qualification)
    one -m converge.cases
    one -m converge.qualification
    ;;
  family-tests|family)
    for m in smc physical weak; do one -m "mix.$m"; done
    if [[ "$1" == family ]]; then
      one -m mix.held
      taskset -c "${CPU:-$cpu}" bash mix/prep.sh
      taskset -c "${CPU:-$cpu}" bash mix/close.sh
      one -m mix.tables
    fi
    ;;
  design-tests|design)
    one -m prospect.meta
    one -m prospect.dev
    one -m prospect.smoke
    if [[ "$1" == design ]]; then
      mapfile -t cpus < <(python -c 'import os;print(*((sorted(os.sched_getaffinity(0))*4)[:4]),sep="\n")')
      bash prospect/public.sh "${cpus[0]}" "${cpus[1]}"
      bash prospect/fine.sh "${cpus[2]}" "${cpus[3]}"
      bash prospect/fit.sh "${cpus[0]}" "${cpus[1]}" "${cpus[2]}"
      one -m prospect.diag
    fi
    ;;
  *) echo 'Choose core|all INPUT_DIR, stock, repeat|full, family-tests|family, design-tests|design.' >&2; exit 2 ;;
esac
