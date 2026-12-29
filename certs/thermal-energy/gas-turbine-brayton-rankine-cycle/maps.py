"""Encode exact, unreduced integer pairs for direct comparison with C11."""


def scaled(x, y, a, b):
    s = 64
    turbine = a * b * y
    compressor = x * s * s
    work = (x - s) * (turbine - compressor)
    unit = a * compressor
    heat = x * s * (a * (y - s) - s * (x - s))
    gap = heat - turbine * (x - s)
    return (work, unit, work, heat, compressor, turbine,
            (work > 0) - (work < 0), (gap > 0) - (gap < 0))


def table(points):
    return "".join(" ".join(map(str, (*p, *scaled(*p)))) + "\n"
                   for p in points).encode("ascii")
