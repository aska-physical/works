"""Exact rectangular cutoffs and open lattice ellipses."""

from fractions import Fraction


def _band(a, b):
    first = 1 / a
    second = min(2 / a, 1 / b)
    runners = []
    if a <= 2 * b:
        runners.append([0, 1])
    if a >= 2 * b:
        runners.append([2, 0])
    return {
        "kind": "bandwidth", "a": str(a), "b": str(b), "aspect": str(a / b),
        "first": str(first), "second": str(second), "ratio": str(second / first),
        "dominant": [[1, 0]], "runners_up": runners,
    }


def _ellipse(a, b, k0):
    modes, cutoff = [], []
    for m in range(int(a * k0) + 1):
        for n in range(int(b * k0) + 1):
            if m == n == 0:
                continue
            kc2 = (m / a) ** 2 + (n / b) ** 2
            if kc2 < k0 ** 2:
                modes.append([m, n, 2 if m and n else 1])
            elif kc2 == k0 ** 2:
                cutoff.append([m, n])
    total = sum(weight for _, _, weight in modes)
    return {
        "kind": "lattice", "a": str(a), "b": str(b), "k0": str(k0),
        "semiaxes": [str(a * k0), str(b * k0)], "modes": modes, "cutoff": cutoff,
        "points": len(modes), "te": len(modes), "tm": total - len(modes), "total": total,
    }


def generate():
    """Sample both sides of the aspect crossover and exact threshold ties."""
    eps = Fraction(1, 2**54)
    for b in (Fraction(1, 2), Fraction(1), Fraction(7, 5)):
        for aspect in (1 + eps, Fraction(4, 3), Fraction(16, 9), 2 - eps, 2, 2 + eps, 3, 5):
            a = b * aspect
            yield _band(a, b)
            thresholds = (1 / a, min(2 / a, 1 / b))
            frequencies = {x * factor for x in thresholds for factor in (1 - eps, 1, 1 + eps)}
            frequencies.update((sum(thresholds) / 2, Fraction(5, 4) / b, 2 / b))
            for k0 in sorted(frequencies):
                yield _ellipse(a, b, k0)
    # The square includes a four-way tie among (0,5), (3,4), (4,3), (5,0).
    for a, b in ((Fraction(1), Fraction(1)), (Fraction(3, 5), Fraction(4, 5))):
        for k0 in (5 - eps, Fraction(5), 5 + eps):
            yield _ellipse(a, b, k0)
