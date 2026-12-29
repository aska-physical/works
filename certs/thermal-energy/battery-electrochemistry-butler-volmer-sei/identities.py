"""Exact polynomial parts of the proofs in PROOFS.md.

A monomial is a sorted tuple of variable names. Equality means that expansion
and collection cancel *every* coefficient over the integers.
"""


class Poly(dict):
    @staticmethod
    def lift(value):
        if type(value) is int:
            return Poly({(): value}) if value else Poly()
        return value

    def __add__(self, other):
        result = Poly(self)
        for key, value in self.lift(other).items():
            result[key] = result.get(key, 0) + value
            if not result[key]:
                del result[key]
        return result

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -value for key, value in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        result = Poly()
        for i, a in self.items():
            for j, b in self.lift(other).items():
                key = tuple(sorted(i + j))
                result[key] = result.get(key, 0) + a * b
                if not result[key]:
                    del result[key]
        return result

    __rmul__ = __mul__

    def __pow__(self, n):
        if type(n) is not int or n < 0:
            raise ValueError("expected a natural exponent")
        result = Poly.lift(1)
        for _ in range(n):
            result = result * self
        return result


def variables(names):
    return (Poly({(name,): 1}) for name in names.split())


def prove():
    results = []

    def check(name, *pairs):
        for left, right in pairs:
            residual = Poly.lift(left) - right
            if residual:
                raise ValueError(f"{name}: nonzero coefficients {residual}")
        results.append(name)

    p, q, j0, u, v, s, t = variables("p q j0 u v s t")

    def numerator(j, a, b):
        return j * (a**2 - b**2)

    check("symmetric reduction and oddness",
          (j0 * (p - q) * (p + q), numerator(j0, p, q)),
          (numerator(j0, q, p), -numerator(j0, p, q)))
    check("strict increase",
          (u * (v**2 - 1) - v * (u**2 - 1), (v - u) * (1 + u * v)))
    # s = |u-1|/(u+1). For 0 <= t <= s, bound t²/(1-t²)
    # by t²/(1-s²) and integrate. Compare the upper bound with |j|/j0.
    check("linear limit",
          ((1 + s)**2 - (1 - s)**2, 4 * s),
          (t**2 * (1 - t**2) - t**2 * (1 - s**2), t**2 * (s - t) * (s + t)),
          (12 * s - (12 * s * (1 - s**2) + 4 * s**3), 8 * s**3),
          (4 * s - 4 * s * (1 - s**2), 4 * s**3))
    # X = z^a, Y = z^(b-a). Forward X-1/Y, reverse 1/X-Y.
    x, y = variables("X Y")
    forward = x * y - 1   # cleared by Y
    reverse = 1 - x * y   # cleared by X
    check("Tafel error on both branches",
          (x * y - forward, 1), (y * x + reverse, 1))
    x2, y2 = variables("X2 Y2")
    check("rectification",
          (x * forward + y * reverse, (x - y) * (x * y - 1)),
          ((x2 * y2 - 1) * y - forward * y2,
           (x2 - x) * y * y2 + (y2 - y)))
    check("passivation", (numerator(0, p, q), 0), (0 * forward, 0))
    check("irreversible power",
          (numerator(j0, p, q) * (p - q), j0 * (p - q)**2 * (p + q)))

    e, loss, ra, rc, i, wall = variables("e loss ra rc i wall")
    check("strict charge ceiling",
          (e - ra * i - (loss + rc * i),
           (ra + rc) * (wall - i) + (e - loss - (ra + rc) * wall)))

    # Finite geometric expansion underlying the exact log remainder.
    series = sum(t**(2 * j) for j in range(64))
    check("coupled charge ceiling",
          ((1 - t**2) * series + t**128, 1),
          (t**128 * (1 - t**2) - t**128 * (1 - s**2), t**128 * (s - t) * (s + t)))

    l0, m, k, root = variables("L0 m k root")
    d = 2 * k - m**2
    # Positive seed, root = 2 L0 m / d. The unseeded case uses c² = 2k.
    c, left, right, beta = variables("c left right beta")
    check("parabolic growth",
          ((l0 * d + 2 * l0 * m**2)**2 - (l0 * d)**2, 2 * k * (2 * l0 * m)**2),
          ((c * root)**2, c**2 * root**2))
    check("convex retention",
          (((1 - beta * (right - l0)) - (1 - beta * (left - l0))) * (right + left),
           -beta * (right**2 - left**2)),
          (2 * k * beta * (right + l0) - 2 * k * beta * (left + l0),
           2 * k * beta * (right - left)))

    n, cap, used = variables("N P used")
    check("electrode capacity obstruction",
          (cap - used, (cap - n) + (n - used)))
    v, r, eff, g, delta = variables("V R eff G delta")
    check("round-trip loss",
          ((v + i * r) - eff * (v - i * r), (1 - eff) * v + (1 + eff) * i * r))
    check("maximum load power",
          (v**2 - 4 * r * i * (v - i * r), (v - 2 * r * i)**2),
          (2 * (v - i * r) - v, v - 2 * r * i),
          (3 * (v - i * r) - (v + i * r), 2 * (v - 2 * r * i)))
    check("steady thermal ceiling",
          (g * delta - i**2 * r, g * delta - i * (v - (v - i * r))),
          ((g * delta - i**2 * r) - (g * delta - u**2 * r), r * (u - i) * (u + i)))
    return results


if __name__ == "__main__":
    print("Checked polynomial identities for", len(prove()), "theorems")
