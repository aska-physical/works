"""Specified test inputs. Values in the first three designs are in SI units."""

from fractions import Fraction as F


# Name, motional inductance, motional capacitance, shunt, resistance, load.
# Include both tangency and a large-loss discriminant with a negative vertex.
DESIGNS = (
    ("quartz", F(2623537, 2**24), F(1, 2**49), F(1, 2**38), 75, F(1, 2**36)),
    ("micromechanical", F(1, 25000), F(1, 10**14), F(3, 10**13), 20, F(1, 10**12)),
    ("ceramic", F(1, 2000), F(1, 10**10), F(1, 10**9), 150, F(3, 10**9)),
    ("below two", 1, 1, 1, F(3, 4), 2),
    ("at two", 1, 1, 1, F(1, 2), 1),
    ("above two without band", 1, 1, 1, F(4, 9), 1),
    ("tangent", 3, 3, 1, 1, 4),
    ("above tangency", 3, 3, 1, F(99, 100), 4),
    ("negative vertex", 1, 1, 1, 4, 1),
    ("small loss", 3, F(1, 2), F(5, 2), F(1, 100), F(1, 3)),
)

# Compliance, permittivity and signed piezoelectric coefficient.
MATERIALS = ((2, 8, 3), (2, 8, -3), (2, 8, 0), (2, 8, 4), (2, 8, -5),
             (F(1, 10**11), F(1, 10**8), F(1, 10**10)))
