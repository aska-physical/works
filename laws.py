"""Exact welding (SI) and powder-bed (mm, s, W) calculations."""

from dataclasses import dataclass
from fractions import Fraction as F

PI_STAR = F(355, 113)
PI_LO = F(3141592653589793238, 10**18)
PI_HI = F(3141592653589793239, 10**18)


def rational(x):
    if type(x) not in (int, F):
        raise TypeError("supply an integer or Fraction")
    return F(x)


def positive(x):
    x = rational(x)
    if x <= 0:
        raise ValueError("positive quantity required")
    return x


def pi_bounds():
    """Adjacent alternating sums for each arctangent in Machin's identity."""
    def pair(d, n):
        terms = [F((-1)**j, (2*j + 1) * d**(2*j + 1)) for j in range(n + 1)]
        return sum(terms[:-1]), sum(terms)

    a_lo, a_hi = pair(5, 16)
    b_lo, b_hi = pair(239, 4)
    return 16*a_lo - 4*b_hi, 16*a_hi - 4*b_lo


def interval_test(factor, threshold):
    """Compare π times a positive rational with a rational threshold."""
    factor, threshold = positive(factor), positive(threshold)
    if PI_LO * factor >= threshold:
        return "above"
    if PI_HI * factor <= threshold:
        return "below"
    return "unresolved"


@dataclass(frozen=True)
class Weld:
    power: F
    efficiency: F
    speed: F
    conductivity: F
    preheat: F

    def __post_init__(self):
        for value in (self.power, self.efficiency, self.speed, self.conductivity):
            positive(value)
        rational(self.preheat)
        if self.efficiency > 1:
            raise ValueError("efficiency exceeds unity")

    @property
    def net(self):
        return F(self.power) * self.efficiency

    @property
    def heat(self):
        return self.net / self.speed

    def rise_times_pi(self, distance):
        return self.net / (2 * self.conductivity * positive(distance))

    def distance_times_pi(self, critical):
        return self.net / (2 * self.conductivity * self.delta(critical))

    def delta(self, critical):
        return positive(rational(critical) - self.preheat)

    def rate_over_pi(self, critical):
        return 2 * self.conductivity * self.delta(critical)**2 / self.heat

    def crossing_times_pi(self, critical):
        return self.distance_times_pi(critical) / self.speed

    def t85_times_pi(self):
        return self.crossing_times_pi(500) - self.crossing_times_pi(800)

    def critical_heat_over_pi(self, critical, limit):
        return 2 * self.conductivity * self.delta(critical)**2 / positive(limit)

    def thickness_squared(self, critical, capacity):
        return self.heat / (positive(capacity) * self.delta(critical))

    def tau_squared(self, critical, capacity, thickness):
        return positive(thickness)**2 / self.thickness_squared(critical, capacity)

    def sheet_rate_over_pi(self, critical, capacity, thickness):
        return (2 * self.conductivity * positive(capacity) * positive(thickness)**2
                * self.delta(critical)**3 / self.heat**2)


@dataclass(frozen=True)
class Track:
    power: F
    speed: F
    hatch: F
    layer: F
    coefficient: F  # C in N² = C P²/v

    def __post_init__(self):
        for value in (self.power, self.speed, self.hatch, self.layer, self.coefficient):
            positive(value)

    @property
    def energy(self):
        return F(self.power) / (self.speed * self.hatch * self.layer)

    @property
    def enthalpy_squared(self):
        return F(self.coefficient) * self.power**2 / self.speed

    def obstructions(self, width, depth, floor, key_limit):
        tests = (self.energy < positive(floor), positive(width) < self.hatch,
                 positive(depth) < self.layer, self.enthalpy_squared > positive(key_limit)**2)
        names = ("low energy", "narrow", "shallow", "keyhole")
        return [label for label, flag in zip(names, tests) if flag]

    def aspect(self, phi):
        """Illustrative closure for D/W, conditional on a supplied calibration."""
        return self.enthalpy_squared / (2 * positive(phi)**2)

    def front_rate(self, projected_gradient):
        return positive(projected_gradient) * self.speed
