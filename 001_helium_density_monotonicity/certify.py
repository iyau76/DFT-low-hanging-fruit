"""Run the finite arithmetic certificates from local integer witnesses."""
import os
import sys
from pathlib import Path
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Assertions required")
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parent))
from kernels.constants import check_moments, check_bounds, check_exterior
from kernels.exterior import certify, T
from kernels.inner_density.grid import cover, group, GRIDS

def main():
    from concurrent.futures import ProcessPoolExecutor
    check_moments()
    check_bounds()
    check_exterior()
    certify(F(0), T, F(9, 10))
    assert F("0.91102821") * F("1.097661") > 1
    cover()
    jobs = min(4, os.cpu_count() or 1, int(os.environ.get("CERT_JOBS", "4")))
    if jobs == 1:
        for tag in GRIDS:
            group(tag)
    else:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            list(pool.map(group, reversed(GRIDS)))
    print("CERTIFIED: small-beta constants, 22200 exterior cells and 23 inner panels conditional on the critical inputs in 006")


if __name__ == "__main__":
    main()
