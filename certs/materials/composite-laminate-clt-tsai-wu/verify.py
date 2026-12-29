"""Read the checked-in evidence and validate its mathematical content."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

import check_laminate
import drift
import failure
from clt import require
from evidence import COUNTEREXAMPLES, PATHS, THEOREMS, decode, stored


FAILURE = ("tsai_wu_ellipsoid", "tsai_wu_singular", "tsai_wu_indefinite",
           "maximum_stress_box", "first_ply_failure")
DRIFT = "binary32_drift"
LAMINATE = tuple(name for name in PATHS if name not in FAILURE and name != DRIFT)


def read():
    files = stored()
    return {name: decode(files[path]) for name, path in PATHS.items()}


def verify(records):
    require(records.keys() == PATHS.keys(), "incorrect inventory")
    check_laminate.verify({k: records[k] for k in LAMINATE})
    failure.verify({k: records[k] for k in FAILURE})
    drift.verify(records[DRIFT])


if __name__ == "__main__":
    verify(read())
    print(f"Verified {len(THEOREMS)} theorem certificates and "
          f"{len(COUNTEREXAMPLES)} counterexamples")
