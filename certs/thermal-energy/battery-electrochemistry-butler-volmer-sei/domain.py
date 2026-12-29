"""Prescribed inputs shared by the certificate writer and the checker."""

from fractions import Fraction as Q
from itertools import product
from math import gcd


def polarisation():
    factors = {Q(p, q) for p, q in product(range(1, 13), repeat=2)}
    for n in (10**2, 10**6, 10**12):
        factors.update((Q(n), Q(1, n), Q(n + 1, n), Q(n, n + 1)))
    yield from product((Q(0), Q(1, 20), Q(1), Q(7, 3)), sorted(factors))


def rectification():
    for b in range(2, 9):
        for a in range(1, b):
            if gcd(a, b) == 1:
                for z in (Q(5, 4), Q(3, 2), Q(2), Q(3), Q(10)):
                    yield a, b, z


def plating():
    # SOC, absolute temperature (K), fixed loss (mV), slope at 298 K (mΩ).
    yield from product((Q(i, 4) for i in range(1, 5)), (273, 298, 313),
                       (0, 30, 60, 90), (0, 3))


def coupled():
    # Same states, with a non-linear charge-transfer loss.
    yield from product((Q(i, 4) for i in range(1, 5)), (273, 298, 313))


def growth():
    # Initial thickness (nm), growth constant (nm²/s), grid parameter.
    for initial, k in ((0, Q(1, 2)), (0, Q(9, 8)), (1, Q(1, 2)), (3, Q(2, 3))):
        for index in range(19):
            yield initial, k, Q(index, 20)


def balance():
    # Available capacities and fraction transferred on the first charge.
    yield from product((2400, 2900, 3000, 3100, 3600), (2500, 3000, 3200),
                       (Q(1, 2), Q(9, 10), Q(1)))


def ohmic():
    # V, Ω, fraction of short-circuit current, Coulombic efficiency, W/K, K.
    yield from product((Q(3), Q(18, 5), Q(21, 5)), (Q(1, 100), Q(1, 20), Q(1, 10)),
                       (Q(0), Q(1, 20), Q(1, 4), Q(1, 2), Q(3, 4), Q(1)),
                       (Q(1), Q(99, 100)), (Q(1, 2), Q(1), Q(3)), (0, 15, 30))


TABLES = {
    "polarisation": polarisation,
    "rectification": rectification,
    "plating": plating,
    "coupled": coupled,
    "growth": growth,
    "balance": balance,
    "ohmic": ohmic,
}
