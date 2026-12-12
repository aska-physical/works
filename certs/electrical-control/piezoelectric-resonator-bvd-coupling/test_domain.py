"""Exercise exact input guards, singularities and the sharp threshold."""

from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bvd import Resonator, material


def test_guards():
    ref = Resonator(1, 1, 1)
    for expected, operation in (
        (TypeError, lambda: Resonator(True, 1, 1)),
        (TypeError, lambda: Resonator(1, "1", 1)),
        (ValueError, lambda: Resonator(0, 1, 1)),
        (ValueError, lambda: Resonator(1, -1, 1)),
        (ValueError, lambda: Resonator(1, 1, 0)),
        (ValueError, lambda: Resonator(1, 1, 1, -1)),
        (ValueError, lambda: ref.at_squared(0)),
        (ValueError, lambda: ref.load_squared(0)),
        (ValueError, lambda: ref.merit_squared),
        (ValueError, lambda: Resonator(1, 1, 1, 1).load_squared(1)),
        (ValueError, lambda: material(0, 1, 0)),
        (ValueError, lambda: material(1, -1, 0)),
    ):
        try:
            operation()
        except expected:
            continue
        raise ValueError("invalid input accepted")
    if ref.at_squared(1).admittance is not None or ref.at_squared(2).impedance is not None:
        raise ValueError("singularity assigned a finite value")


def test_threshold():
    # At exact tangency h = u^2, Cm/C0 = u^2 + 2u. The least change
    # in either direction switches the existence test for the open band.
    for u in (F(1, 10**6), F(1, 3), F(1), F(7)):
        critical = 1 / (u**2 + 2 * u)
        for step in (-1, 0, 1):
            cap = critical * (1 + F(step, 10**40))
            device = Resonator(1, 1, cap, u)
            point = device.at_squared(1 + u)
            witness = device.inductive_witness()
            if (witness is not None) != (step < 0) or point.inductive != (step < 0):
                raise ValueError("sharp shunt threshold")
            if (point.impedance[1] == 0) != (step == 0):
                raise ValueError("incorrect tangency")
            if witness is not None and not device.at_squared(witness).inductive:
                raise ValueError("invalid existence witness")


if __name__ == "__main__":
    test_guards()
    test_threshold()
    print("Input guards, singularities and exact shunt thresholds passed")
