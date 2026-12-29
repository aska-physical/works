"""Illustrative inputs in MPa, seconds, radians per second and unit strain."""

from fractions import Fraction as Q

# Equilibrium modulus, Maxwell spring, relaxation time, parallel dashpot viscosity.
SOLIDS = (
    (1, 3, Q(1, 4), Q(3, 4)),
    (4, 5, Q(2, 3), 3),
    (9, 40, 10, 20),
    (Q(1, 8), 3, Q(1, 100), Q(1, 50)),
)

# Equilibrium modulus, branches (weight, relaxation time), strain amplitude.
SPECTRA = (
    (0, ((5, Q(1, 8)),), Q(1, 1000)),
    (2, ((10, Q(1, 100)), (3, 1), (1, 100)), Q(1, 100)),
    (Q(3, 2), tuple((Q(k, 3), Q(10)**(k-5)) for k in range(1, 10)), Q(1, 200)),
)
FREQUENCIES = (0, Q(1, 10000), Q(1, 100), Q(1, 2), 1, 2, 100, 10000)
BOUNDS = (0, 10, 10**9, 10**30)
SIGNED = (2, ((1, 1), (-2, Q(1, 10))), 10, Q(1, 100))
