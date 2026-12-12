"""Verify the binary table and the three rational separators independently."""

from fractions import Fraction as Q
from hashlib import sha256
import json
import sys


def require(test, reason):
    if not test:
        raise ValueError(reason)


def cuts():
    # Recover each adjacent pair by mediant search. If two fractions p/q, r/s
    # have rq-ps=1, every fraction strictly between has numerator >= p+r.
    term = partial = Q(1)
    for j in range(1, 21):
        term /= j
        partial += term
    mid = Q(0xd3094d, 2**23)
    half = Q(1, 2**24)
    cells = []
    for a, b, k in ((partial, partial + term/21/(1-Q(1, 22)), 2),
                    (mid-half, mid-half, 1), (mid+half, mid+half, 1)):
        p, q, r, s = 1, 1, 2, 1
        while p+r <= 32767:
            if Q(p+r, q+s)**k < a:
                p, q = p+r, q+s
            else:
                r, s = p+r, q+s
        require(r*q - p*s == 1 and Q(p, q)**k < a <= b < Q(r, s)**k,
                "uncertified cut")
        cells.append(dict(left=str(Q(p, q)), right=str(Q(r, s)),
                          bounds=[str(a), str(b)], power=k, least_numerator=p+r))
    return cells


def verify(path):
    n = 131071
    with open(path, "rb") as source:
        data = source.read()
    with open("build/table.bin", "rb") as stream:
        raw = stream.read()
    require(len(raw) == 30*n*4 and sys.byteorder == "little", "table format")
    digest = sha256(raw).hexdigest()
    certificate = json.loads(data)
    require(certificate["sha256"] == digest and certificate["ratio_cuts"] == cuts(),
            "table digest or ratio cuts")
    # Independently bound exp(-1) instead of testing the area ratio against e.
    lower = Q(1)
    for j in range(25, 0, -1):
        lower = 1 - lower/j
    upper = Q(1)
    for j in range(24, 0, -1):
        upper = 1 - upper/j
    words = memoryview(raw).cast("I")
    columns = [words[i:i+n] for i in range(0, len(words), n)]
    counts = [0]*15
    for row in zip(*columns, strict=True):
        d, f, e, m, a, b, p, c, length = row[:9]
        ok, u, v, lost, df, wall, shear, w, h, free, drop, pull, pn, pi, pd, plus, bits = row[9:26]
        middle, work, scale, denominator = row[26:]
        require(ok == 1 and 1 <= f < d < 32768 and 1 <= e <= 512 and 1 <= m <= 64
                and 1 <= a <= 192 and b < 256 and 1 <= p <= 1024 and c <= 128
                and length < 32768, "input domain")
        require(u == d*d and v == f*f and lost+v == u and df*df == u*v, "geometry")
        broken = v*lower.denominator < u*lower.numerator
        require(broken or v*upper.denominator > u*upper.numerator, "ideal limit")
        require(wall == e*m and shear == a*a and w-wall == (e+a)*a
                and h*h <= wall < (h+1)**2, "angle")
        flow = 256*d
        require(free + 768*f == 3*flow and pull-free == drop == b*f
                and (pn+pull) % 2**32 == flow, "back tension")
        require(pi == p*d and plus-pd == 4*c and pd-pi == length*(plus-pd),
                "container shear")
        mid = (d+f)//2
        require(middle == 768*(d-mid) + b*mid and
                pull*mid == 768*d*(mid-f) + middle*f and
                middle-b*d + work == pull-b*d, "two-pass balance")
        steps, rest = divmod(scale, pi)
        rise = pd-pi
        require(rest == 0 and steps > 0 and (steps & (steps-1)) == 0
                and rise <= scale and (steps == 1 or scale < 2*rise)
                and denominator == 2*scale-rise > 0, "exponential bound")
        delta = (d << 24) - 2*0xd3094d*f
        optimum_fails = e >= 256 or (256-e)**2 <= 4*wall
        decisions = (broken, delta <= -f, delta >= f, broken and delta <= -f,
                     shear < wall, shear > wall, w >= 256*a, optimum_fails,
                     wall == h*h, free >= flow, pull >= flow, b > 0, pd > pi,
                     pull == flow, w == 256*a)
        for j, decision in enumerate(decisions):
            counts[j] += decision
            require((bits >> j) & 1 == decision, "decision bit")
        require(bits < 2**15, "reserved bits")
    expected = dict(sha256=digest, rows=n, inputs=9, outputs=21,
                    set_bits_by_index=counts, ratio_cuts=cuts())
    require(data == (json.dumps(expected, indent=2, sort_keys=True) + "\n").encode(),
            "batch certificate")


if __name__ == "__main__":
    try:
        require(len(sys.argv) <= 2, "expected at most one certificate path")
        verify(sys.argv[1] if len(sys.argv) == 2 else "certificates/batch.json")
    except (ValueError, OSError, LookupError, TypeError, RecursionError) as exc:
        sys.exit(f"rejected {exc}")
    print("Verified 131071 rows and three rational cuts")
