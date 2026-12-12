"""Emit integer schedules with rational and π-certified decision words."""

from fractions import Fraction as F

COUNT = 32_771
PI_STAR = F(355, 113)


def classify(row, pi=PI_STAR):
    (power, percent, travel, conductivity, base, critical, limit, lower, upper,
     laser, scan, hatch, layer, width, depth, floor, threshold) = row
    heat = F(power * percent, 100) / F(travel, 1000)  # J/m
    scale = heat / (2 * pi * conductivity)
    rate = (critical - base)**2 / scale
    elapsed = scale / (500 - base) - scale / (800 - base)
    energy = laser / (scan * F(hatch, 1000) * F(layer, 1000))
    enthalpy2 = F(laser**2, scan)  # fixed factors absorbed into threshold
    tests = (rate > limit, elapsed < lower, elapsed > upper, energy < floor,
             width < hatch, depth < layer, enthalpy2 > threshold**2)
    return sum(int(active) << i for i, active in enumerate(tests))


def edges():
    # Equality in rate, then in both time bounds. All four powder-bed
    # comparisons are equalities in each case.
    powder = (200, 400, 100, 50, 100, 50, 100, 10)
    rate = (1775, 80, 4, 40, 35, 600, 226, 1, 1200) + powder
    time = (3337, 80, 3, 25, 48, 800, 20000, 5, 5) + powder
    yield rate
    yield time
    for row, index in ((rate, 6), (time, 0), (rate, 15), (rate, 13),
                       (rate, 14), (rate, 16), (rate, 4), (rate, 9)):
        for delta in (-1, 1):
            yield row[:index] + (row[index] + delta,) + row[index + 1:]
    yield (1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1)
    yield (10000, 100, 100, 100, 499, 1200, 20000, 1200, 1200,
           2000, 5000, 400, 400, 2000, 2000, 1000, 1000)
    yield (1, 1, 100, 100, 0, 1200, 20000, 1200, 1200,
           2000, 1, 1, 1, 2000, 2000, 1000, 1)
    yield (10000, 100, 1, 1, 499, 500, 1, 1, 1,
           1, 5000, 400, 400, 1, 1, 1000, 1000)
    # The exact LoF boundary witness used in the rounding proof.
    yield rate[:9] + (368, 1583, 123, 30, 123, 30, 63, 10)


def schedules():
    fixed = list(edges())
    yield from fixed
    # A fixed 32-bit recurrence keeps fixture bytes independent of library versions.
    state = 0x21354BA9

    def draw(lo, hi):
        nonlocal state
        state = (1664525 * state + 1013904223) & 0xffffffff
        return lo + ((state * (hi + 1 - lo)) >> 32)

    for i in range(COUNT - len(fixed)):
        base = draw(0, 499)
        low = draw(1, 8)
        if i % 4:
            yield (draw(500, 9000), draw(35, 95), draw(1, 30), draw(12, 65),
                   base, draw(base + 1, 1050), draw(1, 350), low, draw(low, 25),
                   draw(50, 650), draw(100, 1800), draw(60, 180), draw(20, 80),
                   draw(40, 230), draw(15, 110), draw(20, 130), draw(2, 26))
        else:
            low = draw(1, 1200)
            yield (draw(1, 10000), draw(1, 100), draw(1, 100), draw(1, 100),
                   base, draw(base + 1, 1200), draw(1, 20000), low, draw(low, 1200),
                   draw(1, 2000), draw(1, 5000), draw(1, 400), draw(1, 400),
                   draw(1, 2000), draw(1, 2000), draw(1, 1000), draw(1, 1000))


def words(row):
    # Every individual thermal bit is monotone in π. Agreement at the
    # endpoints certifies the true word, including the elapsed time bits.
    lo = classify(row, F(3141592653589793238, 10**18))
    hi = classify(row, F(3141592653589793239, 10**18))
    if lo != hi:
        raise ValueError("pi enclosure too wide")
    return classify(row), lo


if __name__ == '__main__':
    for schedule in schedules():
        print(*schedule, *words(schedule))
