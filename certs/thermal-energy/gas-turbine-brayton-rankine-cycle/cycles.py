"""Air-standard Brayton and incompressible Rankine calculations in exact units."""

from fractions import Fraction as Q
from math import isqrt


def rational(value):
    if type(value) not in (int, Q):
        raise TypeError("expected int or Fraction")
    return Q(value)


def exact_peak(ceiling):
    """Return the peak ratio when it exists on the open rational domain."""
    value = rational(ceiling)
    if value <= 1:
        return None
    root = Q(isqrt(value.numerator), isqrt(value.denominator))
    return root if root * root == value else None


def brayton(tau, theta, eta_c=1, eta_t=1, effectiveness=1):
    """Give temperatures in T1 units and work and heat in cp*T1 units."""
    t, h, c, d, e = map(rational, (tau, theta, eta_c, eta_t, effectiveness))
    if t <= 1 or h <= 1 or not (0 < c <= 1 and 0 < d <= 1 and 0 < e <= 1):
        raise ValueError("invalid cycle ratio, efficiency or effectiveness")

    compressor = (t - 1) / c
    turbine = d * h * (1 - 1 / t)
    net = turbine - compressor
    t2 = 1 + compressor
    t4 = h - turbine
    heat = h - t2
    recovered = e * (t4 - t2)
    fired = heat - recovered
    ceiling = c * d * h

    return dict(tau=t, theta=h, eta_c=c, eta_t=d, effectiveness=e,
                t2=t2, t4=t4, compressor=compressor, turbine=turbine, net=net,
                ceiling=ceiling, peak_tau=exact_peak(ceiling), bwr=compressor / turbine,
                carnot=1 - 1 / h, heat=heat, recovered=recovered, heat_regen=fired,
                efficiency=net / heat if heat > 0 and net > 0 else None,
                efficiency_regen=net / fired if fired > 0 and net > 0 else None)


def rankine(v_f, delta_p, eta_p, steam_work):
    """Accept m^3/kg, kPa, pump efficiency and delivered turbine kJ/kg."""
    volume, pressure, pump, work = map(rational, (v_f, delta_p, eta_p, steam_work))
    if min(volume, pressure, pump, work) <= 0 or pump > 1:
        raise ValueError("invalid Rankine pump or turbine data")
    demand = volume * pressure / pump
    return dict(v_f=volume, delta_p=pressure, eta_p=pump, steam_work=work,
                pump_work=demand, rankine_bwr=demand / work)
