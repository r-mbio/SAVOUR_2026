"""SAVOUR core."""
import os as _os

# Cap BLAS/OpenMP threads (before numpy/sklearn/torch are imported). On shared many-core hosts the
# default of "all cores" makes tiny matrix operations 50-100x slower through thread contention
# (observed: a 2 s discovery run taking > 10 min). Override by exporting the variables yourself.
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    _os.environ.setdefault(_v, str(min(8, _os.cpu_count() or 1)))

