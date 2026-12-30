# Source from the study root. Keep caches and locally generated data in this copy.
export PYTHONDONTWRITEBYTECODE=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export picaso_refdata="$PWD/reference" PYSYN_CDBS="$PWD/reference/stellar_grids"
export NUMBA_CACHE_DIR="$PWD/cache/numba" MPLCONFIGDIR="$PWD/cache/mpl"
export XDG_CACHE_HOME="$PWD/cache" TMPDIR="$PWD/work"
mkdir -p cache work
