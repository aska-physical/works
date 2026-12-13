"""Compare the integer-index decision with direct enumeration of rpm bands."""

from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

from crosscheck import speed
from dynamics import classify, edge_ratios


def enumerate_bands(z, q, longest):
    if q < 2*z*(1+z):
        return []
    (a, b), (c, d) = edge_ratios(z, q)

    def margin(r):
        x = r*r-1
        return x*x + (2*z*r)**2 - 2*q*x

    if q == 2*z*(1+z):
        valid = (a, b) == (c, d) and a*a <= 1+2*z <= b*b
    else:
        valid = (1 < a <= b < c <= d and margin(a) >= 0 >= margin(b)
                 and margin(c) <= 0 <= margin(d))
    if not valid:
        raise ValueError("incorrect frequency brackets")

    # Every relevant index satisfies n < t*r <= longest*d.
    return [(speed(a, z, n, 1000, 4)[0], speed(b, z, n, 1000, 4)[1],
             speed(c, z, n, 1000, 4)[0], speed(d, z, n, 1000, 4)[1])
            for n in range(1 + int(longest*d))]


def direct(rpm, bands):
    if any(b < rpm < c for _, b, c, _ in bands):
        return "unstable"
    if any(a <= rpm <= d for a, _, _, d in bands):
        return "boundary unresolved"
    return "stable"


def main():
    counts = {"stable": 0, "unstable": 0, "boundary unresolved": 0}
    for z in (Q(401, 80400), Q(1, 100), Q(17, 128)):
        floor = 2*z*(1+z)
        for q in (floor/2, floor, 129*floor/128, Q(401, 40000), Q(1, 5)):
            bands = enumerate_bands(z, q, 40)
            times = map(Q, ("1/5", "1/2", "3/4", "1", "5/4", "2", "7/3", "5", "13", "40"))
            speeds = {15000/t for t in times}
            # x=y at r=201/200 for the first damping, so these are exact matches.
            speeds.update(Q(15000*201, 200)/(n+Q(3, 4)) for n in (0, 1, 31))
            for a, b, c, d in bands[:2]:
                for edge in ((a+b)/2, (c+d)/2):
                    speeds.update(edge+Q(i, 10**6) for i in (-1, 0, 1))
            for rpm in sorted(speeds):
                if 15000/rpm > 40:
                    raise ValueError("rpm outside enumerated range")
                expected = direct(rpm, bands)
                actual = classify(rpm, z, q, 1000, 4)
                if expected != actual:
                    raise ValueError(f"{z=} {q=} {rpm=} {expected=} {actual=}")
                counts[actual] += 1
    print(f"Direct lobe enumeration matched {sum(counts.values())} decisions {counts}")


if __name__ == "__main__":
    main()
