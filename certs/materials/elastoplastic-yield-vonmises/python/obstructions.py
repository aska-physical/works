"""Diagonal counterexamples to unretracted stepping and pressure subtraction."""

import struct
from fractions import Fraction as F


def require(ok, message):
    if not ok:
        raise ValueError(message)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def advance(x, h, direction):
    return tuple(a + h*b for a, b in zip(x, direction, strict=True))


def vm2(x):
    require(sum(x) == 0, "exact trace")
    return F(3, 2)*dot(x, x)


def stepping():
    # Y = 2G = 1. Use diagonal components in a principal frame.
    s = (F(2, 3), F(-1, 3), F(-1, 3))
    star = (F(1, 3), F(1, 3), F(-2, 3))
    n = tuple(F(3, 2)*x for x in s)
    tangent = (0, 1, -1)
    tilted = advance(n, 1, tangent)
    h = F(1, 4)
    require(vm2(s) == vm2(star) == 1 and dot(n, tangent) == 0, "tangent plane")
    # At the old stress, consistency sets the multiplier rate to one
    # for both loading/flow choices. The stress rates are ±tangent.
    for load, flow, sense in ((tilted, n, 1), (n, tilted, -1)):
        require(dot(n, load) == dot(n, flow) > 0, "loading")
        rate = advance(load, -1, flow)
        euler = advance(s, h, rate)
        require(rate == tuple(sense*x for x in tangent), "rate")
        require(vm2(euler) == 1 + h*h*vm2(rate) == F(19, 16) > 1, "Euler drift")
    gap = advance(s, -1, star)
    require(dot(gap, n) == F(1, 2), "associated support")
    require(dot(s, tilted) == 1 and dot(gap, tilted) == F(-1, 2), "lost support")
    print("Euler steps=2 vm²=19/16 nonassociated support=-1/2 per unit multiplier")


def f32(x):
    return struct.unpack(">f", struct.pack(">f", x))[0]


def total(x, y, z):
    return f32(f32(x+y)+z)


def subtract_pressure(p, dev):
    stress = tuple(f32(p + f32(x)) for x in dev)
    mean = f32(total(*stress)/3)
    residual = tuple(f32(x-mean) for x in stress)
    squared = f32(1.5*total(*(f32(x*x) for x in residual)))
    return mean, residual, squared


def cancellation():
    y = F(31, 1000)
    threshold = f32(f32(y)*f32(y))
    for sign in (-1, 1):
        for axis in range(3):
            s = tuple(F(sign*(2 if j == axis else -1), 100) for j in range(3))
            require(vm2(s) == F(9, 10000) < y*y, "exact inside")
            mean, low, control = subtract_pressure(0, s)
            require(mean == total(*low) == 0 and control < threshold, "unshifted control")
            mean, high, rounded = subtract_pressure(100000, s)
            expected = tuple(F(sign*(3 if j == axis else -1), 128) for j in range(3))
            require(mean == 100000 and high == expected, "rounded components")
            require(total(*high) == F(sign, 128), "lost trace cancellation")
            require(rounded == F(33, 32768) > threshold and rounded > y*y, "false yield")
    print("binary32 false positives=6 trace=±1/128 vm²=33/32768 exact=9/10000")


if __name__ == "__main__":
    stepping()
    cancellation()
