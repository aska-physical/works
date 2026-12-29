"""Reference inputs and canonical wire format shared by writer and reader."""

from fractions import Fraction as Q
import json
from pathlib import Path
from typing import NamedTuple

ROOT = Path(__file__).resolve().parent
TABLES = ("invariants", "partitions", "outside", "solidification", "strength", "holds", "binary32")


class Diagram(NamedTuple):
    name: str
    temperature: int
    phases: tuple[str, str, str]  # low product, reacting parent, high product
    constituent: str
    a: Q
    e: Q
    b: Q
    interior: tuple[Q, ...]
    outside: tuple[Q, ...]

    def charges(self):
        return sorted((self.a, self.e, self.b, *self.interior))


# Rounded diagram readings, in degrees Celsius and mass per cent of Sn, Si or C.
SOLDER = Diagram("Pb–Sn", 183, ("Pb-rich", "liquid", "Sn-rich"), "eutectic",
                 Q("18.3"), Q("61.9"), Q("97.8"), tuple(map(Q, (40, 60, 70, 90))),
                 (Q(10), Q(99)))
CASTING = Diagram("Al–Si", 577, ("Al-rich", "liquid", "Si-rich"), "eutectic",
                  Q("1.65"), Q("12.6"), Q("99.83"), tuple(map(Q, (7, 10, 15, 20))),
                  (Q(1), Q("99.9")))
IRON = Diagram("Fe–Fe₃C eutectic", 1147, ("austenite", "liquid", "cementite"),
               "ledeburite", Q("2.14"), Q("4.30"), Q("6.70"),
               tuple(map(Q, ("3", "3.5", "4.5", "5.25"))), (Q(2),))
STEEL = Diagram("Fe–Fe₃C eutectoid", 727, ("ferrite", "austenite", "cementite"),
                "pearlite", Q("0.022"), Q("0.76"), Q("6.70"),
                tuple(map(Q, ("0.20", "0.40", "1", "1.2"))), (Q("0.01"),))
DIAGRAMS = (SOLDER, CASTING, IRON, STEEL)

# Charge and maximum fraction removed per step. Shorten the last step to land
# on the invariant without ever extrapolating past the eutectic composition.
PATHS = (
    (SOLDER, Q(40), Q(1, 8)), (SOLDER, Q(40), Q(1, 16)),
    (CASTING, Q(7), Q(1, 3)), (CASTING, Q(7), Q(1, 10)), (CASTING, Q(7), Q(1, 20)),
    (IRON, Q(3), Q(1, 8)), (IRON, Q(3), Q(1, 16)),
    (CASTING, CASTING.a, Q(1, 5)),
)

# Illustrative shear-equivalent stresses in MPa, lengths in micrometres.
BASE, SLOPE, MODULUS = 100, 300, 26000
CRITICAL_ROOT = Q(1, 10)
ROOTS = tuple(map(Q, ("10", "5", "4", "3", "2", "1", "1/2", "1/5", "1/10",
                     "1/11", "1/16", "1/20", "1/40")))

# An illustrative isothermal slice for initially eutectoid austenite.
HOLD_TEMP, START, FINISH = 650, 5, 60
TIMES = tuple(map(Q, ("1", "5", "25/2", "60", "90")))


def encode(value):
    if isinstance(value, Q):
        return str(value)
    raise TypeError("only integer and rational numerical values are supported")


def serialise(rows):
    return "".join(json.dumps(row, ensure_ascii=False, sort_keys=True, default=encode,
                              allow_nan=False, separators=(",", ":")) + "\n"
                   for row in rows).encode("utf-8")
