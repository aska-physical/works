"""Rational witnesses for drawing and extrusion under constant flow stress."""

from fractions import Fraction as F
from math import isqrt
import json
import sys


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def square_root(value):
    root = F(isqrt(value.numerator), isqrt(value.denominator))
    check(root * root == value, "expected a rational square")
    return root


def work(strain, mu, k, alpha):
    friction = strain * mu / alpha
    redundant = k * alpha
    return dict(alpha=alpha, homogeneous=strain, friction=friction,
                redundant=redundant, total=strain + friction + redundant)


def angle():
    """The strain is prescribed independently of a diameter grid."""
    strain, mu, k = F(1, 2), F(1, 32), F(1)
    a = square_root(strain * mu / k)
    minimum = work(strain, mu, k, a)
    friction_slope = -strain * mu / a**2
    check(friction_slope + k == 0 and k > 0, "marginal slopes")
    # Match all three coefficients of t [w(t) - w(a)] to k (t - a)^2.
    coefficients = (strain * mu, strain - minimum["total"], k)
    check(coefficients == (k * a**2, -2 * k * a, k), "strict minimum")
    shallow = work(strain, mu, k, F(1, 64))
    steep = work(strain, mu, k, F(1, 2))
    check(0 < shallow["alpha"] < a < steep["alpha"], "interior angle")
    check(shallow["friction"] > strain + shallow["redundant"], "shallow die")
    check(steep["redundant"] > steep["friction"], "steep die")
    for row in (shallow, steep):
        t = row["alpha"]
        gap = k * (t - a)**2 / t
        check(row["total"] == minimum["total"] + gap, "work gap")
        check(minimum["total"] < 1 < row["total"], "tensile obstruction")
        row["excess_over_minimum"] = gap
    return dict(mu=mu, k=k, minimum=minimum, friction_slope=friction_slope,
                redundant_slope=k, gap_coefficients_ascending=coefficients,
                shallow=shallow, steep=steep)


def angle_from_diameters():
    """Enclose the optimum when the true strain is a logarithm."""
    d0, df, mu, k = 9, 7, F(1, 32), F(1)
    z = F(d0 - df, d0 + df)
    # Four times atanh(z), bounding the omitted terms by a geometric sum.
    n = 14
    low = sum(4 * z**i / i for i in range(1, 2*n, 2))
    high = low + 4 * z**(2*n + 1) / ((2*n + 1) * (1 - z**2))
    check(F(1, 2) < low < high < F(51, 100), "strain interval")
    scale = 10**18
    least = F(isqrt(int(low * mu * scale**2 / k)), scale)
    most = F(isqrt(int(high * mu * scale**2 / k)) + 1, scale)
    check(k * least**2 <= mu * low < mu * high < k * most**2,
          "square root enclosure")
    check(0 < most - least <= F(2, scale), "angle width")
    bounds = low + 2*k*least, high + 2*k*most
    check(bounds[1] < work(low, mu, k, F(1, 8))["total"] < 1, "minimum work")
    check(work(high, mu, k, F(1, 8))["total"] < 1, "admissible die")
    for alpha in (F(1, 64), F(1, 2)):
        check(work(low, mu, k, alpha)["total"] > 1, "excessive draw")
    return dict(diameters=[d0, df], reduction=1 - F(df, d0)**2, mu=mu, k=k,
                z=z, terms=n, strain=[low, high], optimum=[least, most],
                minimum_work=bounds)


def sachs(back, B, attenuation):
    """Axial stress divided by flow stress, with attenuation (A/A0)^B."""
    return (1 + B) / B * (1 - attenuation) + back * attenuation


def back_pull():
    B, b = F(1), F(1, 4)
    # B = 1 gives an affine pressure in area, so endpoint averaging is exact.
    q = F(4, 5)**2
    profile = []
    for x in (F(1), F(9, 10)**2, q):
        free, loaded = sachs(0, B, x), sachs(b, B, x)
        p0, p = 1 - free, 1 - loaded
        check(0 < p < p0 and p0 - p == loaded - free == b*x, "pressure relief")
        profile.append(dict(area_ratio=x, free_stress=free, stress=loaded,
                            free_pressure=p0, pressure=p))
    mean = (profile[0]["pressure"] + profile[-1]["pressure"]) / 2
    mean_free = (profile[0]["free_pressure"] + profile[-1]["free_pressure"]) / 2
    check(mean_free - mean == b * (1 + q) / 2, "mean relief")
    check(sachs(b, B, q)*q - b == (1 + B)*(1 - q)*mean, "axial balance")

    limit = (1 - b) / (2 - b)
    free_limit = F(1, 2)
    check(sachs(b, B, 1 - limit) == sachs(0, B, 1 - free_limit) == 1,
          "limiting stress")
    trial = F(3, 4)**2
    free, loaded = sachs(0, B, trial), sachs(b, B, trial)
    check(1 - q < limit < 1 - trial < free_limit, "reduced draft limit")
    check(free < 1 < loaded, "back tension rules out this draft")
    return dict(B=B, back=b, profile=profile, mean_pressure=mean,
                free_mean_pressure=mean_free, maximum_reduction=limit,
                free_maximum_reduction=free_limit,
                obstruction=dict(area_ratio=trial, free_stress=free,
                                 required_stress=loaded))


def draft(back, diameters):
    """Consecutive dies with no change in tension between stands.

    Areas, forces and volumes omit their common factor of pi/4.
    """
    if not 0 <= back < 1 or len(diameters) < 2 or diameters[-1] <= 0:
        raise ValueError("need 0 <= b < 1 and at least two positive diameters")
    B, flux, volume = F(1, 2), F(200), F(500)
    tension, retained = back, F(1)
    power, energy = F(0), F(0)
    passes = []
    for d, f in zip(diameters, diameters[1:]):
        if f >= d:
            raise ValueError("diameters must decrease strictly")
        t = F(f, d)  # q^B is the diameter ratio here.
        draw = sachs(tension, B, t)
        if draw >= 1:
            raise ValueError("insufficient tensile reserve")
        check(draw - tension > 2*(1 - t)/t, "work must exceed ideal strain")
        retained *= t**2
        area_in, area_out = d**2, f**2
        speed_in, speed_out = flux / area_in, flux / area_out
        len_in, len_out = volume / area_in, volume / area_out
        check(area_out * speed_out == area_in * speed_in == flux, "flux")
        check(area_out * len_out == area_in * len_in == volume, "volume")
        pull, brake = area_out * draw, area_in * tension
        net_power = pull * speed_out - brake * speed_in
        net_work = pull * len_out - brake * len_in
        check(net_power == flux * (draw - tension), "power balance")
        check(net_work == volume * (draw - tension), "work balance")
        power += net_power
        energy += net_work
        passes.append(dict(diameters=[d, f], speeds=[speed_in, speed_out],
                           lengths=[len_in, len_out], reduction=1 - t**2,
                           back=tension, draw=draw, exit_pressure=1 - draw,
                           power=net_power, work=net_work))
        tension = draw
    ratio = F(diameters[-1], diameters[0])
    check(retained == ratio**2, "product of retained areas")
    check(tension == 3 - (3 - back) * ratio, "integrated stress")
    check(power == flux * (tension - back), "intermediate powers cancel")
    check(energy == volume * (tension - back), "intermediate works cancel")
    return dict(B=B, passes=passes, flux=flux, volume=volume,
                reduction=1 - retained, power=power, work=energy)


def exp_bounds(x):
    """The ratio after the first omitted term never exceeds x/22."""
    check(0 <= x <= 1, "exponential argument")
    total = term = F(1)
    for i in range(1, 21):
        term *= x / i
        total += term
    return total, total + term * x / 21 / (1 - x / 22)


def extrusion():
    # The common die load follows by solving sachs(-die, B, q^B) = 0.
    B, q = F(1, 2), F(4, 9)
    die = (1 + B) / B * (1 / square_root(q) - 1)
    check(die > 0 and sachs(-die, B, square_root(q)) == 0, "die load")
    diameter, mu = 10, F(1, 12)
    shear = mu * die
    rows = []
    for length in (0, 5, 10, 20):
        x = F(length, diameter)
        direct = die + 4 * shear * x
        indirect = die
        check((direct - indirect) * diameter**2 ==
              4 * shear * diameter * length, "container force")
        lo, hi = exp_bounds(4 * mu * x)
        if length:
            check(indirect < direct < die * lo < die * hi, "wall friction")
            check(rows[-1]["direct"] < direct, "constant shear growth")
            check(rows[-1]["direct_exponential"][1] < die*lo, "exponential growth")
            check(rows[-1]["indirect"] == indirect, "indirect invariance")
        else:
            check(indirect == direct == die*lo == die*hi, "zero length")
        rows.append(dict(length=length, length_ratio=x, direct=direct,
                         indirect=indirect, direct_exponential=[die*lo, die*hi]))
    return dict(B=B, area_ratio=q, diameter=diameter, mu_container=mu,
                die_pressure=die, constant_shear=shear, rows=rows)


def certificate(args):
    if not args:
        return dict(prescribed_strain=angle(), wire=angle_from_diameters(),
                    back_pull=back_pull(), draft=draft(F(1, 10), [10, 9, 8, 7]),
                    extrusion=extrusion())
    if (args[0] != "--draft" or len(args) < 5 or
            any(not (s.isascii() and s.isdecimal()) for s in args[1:])):
        raise ValueError("expected --draft b_num b_den D0 D1 [D2 ...]")
    numerator, denominator, *diameters = map(int, args[1:])
    if not denominator:
        raise ValueError("zero denominator")
    return draft(F(numerator, denominator), diameters)


if __name__ == "__main__":
    try:
        print(json.dumps(certificate(sys.argv[1:]), indent=2, sort_keys=True,
                         default=str, allow_nan=False))
    except ValueError as error:
        print(error, file=sys.stderr)
        sys.exit(2)
