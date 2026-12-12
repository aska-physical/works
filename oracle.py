"""Exact, independent reference for the casting certificates and batch labels."""

from fractions import Fraction as Q
import hashlib
import json
import struct


class Failure(ValueError):
    """A mathematical invariant or a byte comparison failed."""


def require(condition, reason):
    if not condition:
        raise Failure(reason)


def positive(*values):
    for value in values:
        if type(value) not in (int, Q) or value <= 0:
            raise ValueError("expected a positive exact number")


def modulus(volume, area):
    positive(volume, area)
    return Q(volume, area)


def freeze(volume, area, constant, exponent=2):
    positive(constant)
    if type(exponent) is not int or exponent < 1:
        raise ValueError("expected a positive integer exponent")
    return constant * modulus(volume, area) ** exponent


def box(length, width, thickness):
    positive(length, width, thickness)
    volume = length * width * thickness
    area = 2 * (length * width + thickness * (length + width))
    return volume, area, modulus(volume, area)


def shapes():
    # The equal-volume sphere need never be assigned a rational radius.
    v, area, m = box(27, 27, 1)
    cube_v, cube_area, cube_m = box(9, 9, 9)
    require(v == cube_v and cube_m == Q(9, 6), "equal volume cube")
    require(m == Q(27, 58) and m < Q(1, 2), "edge loss")
    # M_sphere^3 = V/(36 pi), and the disc lies strictly inside its square.
    sphere_lower = Q(v, 36 * 4)
    require(sphere_lower > cube_m**3 > m**3, "shape order")
    constant = Q(7, 3)
    powers = []
    for n in (1, 2, 3, 5, 17):
        times = [freeze(v, a, constant, n) for a in (area, cube_area)]
        for a, time in zip((area, cube_area), times):
            require(time * 3 * a**n == 7 * v**n, "cleared integer law")
        require(times[0] < times[1], "time order")
        powers.append(dict(exponent=n, plate=times[0], cube=times[1]))
    return dict(volume=v, plate=[27, 27, 1], cube_edge=9,
                sphere_modulus_cubed_strict_lower_bound=sphere_lower,
                cube_modulus=cube_m, plate_modulus=m, plate_area=area,
                cube_area=cube_area, B=constant, times=powers)


KAPPA = Q(6, 5)
A, B0, C = Q(1, 10), Q(1, 20), Q(1)


def caine_limit(y, a=A, b=B0, c=C):
    positive(y, a, b, c)
    if y <= b:
        raise ValueError("outside the positive branch of the Caine curve")
    return Q(a, y - b) + c


def feeding(vc, ac, vr, ar, eta, beta):
    positive(eta, beta)
    if eta > 1 or beta > 1:
        raise ValueError("fraction above one")
    mc, mr = modulus(vc, ac), modulus(vr, ar)
    x, y = mr / mc, Q(vr, vc)
    threshold = caine_limit(y)
    time_ratio = freeze(vr, ar, 1) / freeze(vc, ac, 1)
    surplus = eta * vr - beta * (vc + vr)
    tests = [x >= KAPPA, x >= threshold, surplus >= 0]
    require(tests[0] == (time_ratio >= Q(36, 25)), "timing margin")
    require(tests[1] == ((x - C) * (y - B0) >= A), "Caine clearance")
    return dict(inputs=[vc, ac, vr, ar, eta, beta], Mc=mc, Mr=mr, X=x, Y=y,
                time_ratio=time_ratio, caine_limit=threshold, feed_surplus=surplus,
                passes=tests, accepted=all(tests))


def risers():
    # All three inequalities are tight in the first design.
    cases = {
        "boundary": feeding(240, 240, 132, 110, Q(31, 100), Q(11, 100)),
        "early_freeze": feeding(200, 200, 100, 125, Q(1, 5), Q(1, 20)),
        "lost_margin": feeding(200, 200, 220, 200, Q(1, 5), Q(1, 20)),
        "feed_deficit": feeding(200, 200, 80, 50, Q(1, 10), Q(1, 20)),
    }
    boundary = cases["boundary"]
    require(boundary["X"] == boundary["caine_limit"] == KAPPA and
            boundary["feed_surplus"] == 0 and boundary["accepted"], "boundary")
    require(cases["early_freeze"]["time_ratio"] == Q(16, 25) and
            cases["early_freeze"]["feed_surplus"] > 0, "premature freeze")
    require(cases["lost_margin"]["passes"] == [False, True, True], "margin only")
    require(cases["feed_deficit"]["passes"] == [True, True, False] and
            cases["feed_deficit"]["feed_surplus"] == -6, "missing liquid")
    return dict(kappa=KAPPA, caine_abc=[A, B0, C], cases=cases)


def cylinder(d, h, side, ends):
    """Return V/pi, effective A/pi and modulus. The base joint may be adiabatic."""
    positive(d, h, side)
    if side > 1 or type(ends) not in (int, Q) or not 0 <= ends <= 2:
        raise ValueError("invalid thermal weights")
    v = Q(d**2 * h, 4)
    area = side * d * h + Q(ends * d**2, 4)
    return v, area, modulus(v, area)


def optimum(side, ends):
    positive(side, ends)
    if side > 1 or ends > 2:
        raise ValueError("invalid thermal weights")
    return Q(ends, 2 * side)


def cylinders():
    cases = []
    for name, s, e, expected in (
        ("closed", 1, 2, 1),
        ("cooling_top", 1, 1, Q(1, 2)),
        ("half_side_loss", Q(1, 2), 1, 1),
    ):
        best = optimum(s, e)
        require(best == expected, "aspect optimum")
        # At target M = 1, D = 4s + e/x. Pi divides out of the yield.
        d0 = 4 * s + e / best
        v0, area0, m0 = cylinder(d0, best * d0, s, e)
        require(m0 == 1 and area0 == v0, "target modulus")
        samples = []
        for u in (Q(1, 2), Q(1), Q(2), Q(3)):
            x = best * u
            d = 4 * s + e / x
            v, area, m = cylinder(d, x * d, s, e)
            excess = (u - 1)**2 * (8 * u + 1) / (27 * u**2)
            require(m == m0 and v / v0 == 1 + excess, "metal at fixed modulus")
            # A^3/V^2 is invariant under a uniform change of scale.
            require((area / area0)**3 * (v0 / v)**2 == 1 + excess,
                    "area at fixed volume")
            require((excess == 0) == (x == best) and excess >= 0, "strict minimum")
            samples.append(dict(aspect=x, diameter=d, volume_over_pi=v,
                                extra_fraction=excess, yield_fraction=4 * v0 / (4 * v0 + v)))
        cases.append(dict(boundary=name, side=s, ends=e, optimum=best, samples=samples))
    fixed = []
    for d, h in ((3, 24), (6, 6), (12, Q(3, 2))):
        v, area, m = cylinder(d, h, 1, 2)
        require(v == 54 and m == Q(d * h, 2 * (d + 2 * h)), "closed cylinder")
        require((area == 54 and m == 1) if d == h else (area > 54 and m < 1),
                "fixed volume optimum")
        fixed.append(dict(diameter=d, height=h, area_over_pi=area, modulus=m))
    # Insulating the last end removes the interior optimum.
    v1, a1, m1 = cylinder(2, 2, 1, 0)
    v2, a2, m2 = cylinder(4, Q(1, 2), 1, 0)
    require(v1 == v2 and a2 * 2 == a1 and m2 == 2 * m1, "no cooling ends")
    return dict(closed_at_54_pi=fixed, target_modulus=1, casting_over_optimum_riser=4, cases=cases,
                both_ends_adiabatic=dict(volume_over_pi=v1, diameters=[2, 4],
                                         areas_over_pi=[a1, a2], moduli=[m1, m2]))


def path(sections):
    if len(sections) < 2:
        raise ValueError("a path needs at least two sections")
    moduli = [modulus(v, a) for v, a in sections]
    times = [freeze(v, a, 1) for v, a in sections]
    failed = [i for i in range(len(moduli) - 1) if moduli[i] >= moduli[i + 1]]
    require(failed == [i for i in range(len(times) - 1) if times[i] >= times[i + 1]],
            "directional order")
    return dict(sections=sections, moduli=moduli, times=times, failed_edges=failed)


def tapers():
    good = path([(1, 2), (200, 200), (11, 10), (120, 100)])
    neck = path([(1, 2), (200, 200), (3, 4), (120, 100)])
    tie = path([(1, 2), (200, 200), (1, 1), (120, 100)])
    require(not good["failed_edges"] and neck["failed_edges"] == tie["failed_edges"] == [1],
            "neck and plateau")
    require(neck["times"][2] == Q(9, 16) < neck["times"][1] < neck["times"][3],
            "isolated hot spot")
    supply = feeding(200, 200, 120, 100, Q(1, 5), Q(1, 20))
    require(supply["accepted"], "supply at riser")
    return dict(increasing=good, early_neck=neck, plateau=tie, supply=supply)


def binary32(value):
    """Nearest positive normal binary32 as a rational, ties to even."""
    positive(value)
    value = Q(value)
    power = value.numerator.bit_length() - value.denominator.bit_length()
    if value < Q(2)**power:
        power -= 1
    if not -126 <= power <= 127:
        raise ValueError("outside normal input range")
    unit = Q(2)**(power - 23)
    whole, rem = divmod(value, unit)
    if 2 * rem > unit or (2 * rem == unit and whole % 2):
        whole += 1
    rounded = whole * unit
    if rounded >= 2**128:
        raise ValueError("binary32 overflow")
    return rounded


FLIP = (211, 286, 107, 119)


def rounding():
    vc, ac, vr, ar = FLIP
    case = feeding(vc, ac, vr, ar, Q(1, 5), Q(1, 20))
    gap = case["caine_limit"] - case["X"]
    require(case["passes"] == [True, False, True] and gap == Q(1, 48435261),
            "exact Caine rejection")
    f = binary32
    mc, mr, y = f(Q(vc, ac)), f(Q(vr, ar)), f(Q(vr, vc))
    x = f(mr / mc)
    den = f(y - f(B0))
    delta = f(f(A) / den)
    limit = f(delta + f(C))
    require(x == limit and 1 <= x < 2, "binary32 false acceptance")
    word = 127 * 2**23 + int((x - 1) * 2**23)
    require(word == 0x3f9c0088, "binary32 word")
    route = path([(1, 2), (vc, ac), (4, 5), (vr, ar)])
    require(not route["failed_edges"], "rounding example needs an open path")
    return dict(exact=case, path=route, gap=gap, binary32=dict(
        Mc=mc, Mr=mr, X=x, Y=y, a=f(A), b=f(B0), denominator=den,
        increment=delta, limit=limit, common_word=hex(word), passes=x >= limit))


def proofs():
    return {"shape": shapes(), "feeding": risers(), "cylinder": cylinders(),
            "direction": tapers(), "rounding": rounding()}


LIMITS = (450, 450, 450, 450, 10000, 10000, 450, 450, 450, 450,
          100, 100, 4, 2, 10000, 10000, 20, 20, 20)
COUNT = 262143
TIE = (240, 240, 132, 110, 3100, 1100, 1, 2, 11, 10, 10, 10, 4, 2, 1, 1, 18, 18, 1)


def verdict(row):
    """Use rational definitions, independently of the native integer tests."""
    if len(row) != len(LIMITS) or any(type(v) is not int or not 1 <= v <= limit
                                      for v, limit in zip(row, LIMITS)):
        raise ValueError("bad input column")
    (vc, ac, vr, ar, eta, beta, v1, a1, vn, an, d, h, side, ends,
     constant, target, length, width, thickness) = row
    mc, mr = modulus(vc, ac), modulus(vr, ar)
    first, neck = modulus(v1, a1), modulus(vn, an)
    x, y = mr / mc, Q(vr, vc)
    aspect = Q(h, d)
    best = optimum(Q(side, 4), ends)
    volume, _, m = box(length, width, thickness)
    bits = (
        x >= KAPPA,
        y > B0 and x >= caine_limit(y),
        Q(eta, 10000) * vr >= Q(beta, 10000) * (vc + vr),
        first < mc,
        mc < neck,
        neck < mr,
        aspect == best,
        aspect > best,
        freeze(vc, ac, constant) >= target,
        m**3 < Q(volume, 216),
        m >= Q(9, 10) * Q(thickness, 2),
    )
    return sum(1 << bit for bit, yes in enumerate(bits) if yes)


def fixtures():
    yield TIE
    yield (1,) * len(LIMITS)
    yield LIMITS
    yield FLIP + (2000, 500, 1, 2, 4, 5) + TIE[10:]
    for vr in (9, 10, 11):
        yield (200, 200, vr, 1) + TIE[4:]
    for vr, ar, eta in ((100, 125, 2000), (220, 200, 2000), (80, 50, 1000)):
        yield (200, 200, vr, ar, eta, 500) + TIE[6:]
    for neck in ((11, 10), (3, 4), (1, 1)):
        yield (200, 200, 120, 100, 2000, 500, 1, 2) + neck + TIE[10:]
    # Cross all feasible threshold patterns, including weak and reversed paths.
    for vr, ar in ((100, 100), (110, 100), (220, 200), (50, 40), (120, 100)):
        for eta in (1, 10000):
            for v1 in (1, 3):
                for vn, an in ((1, 2), (1, 1), (21, 20), (2, 1)):
                    for h in (9, 10, 11):
                        for target in (1, 2):
                            for dims in ((9, 9, 9), (10, 10, 1), (20, 20, 1)):
                                yield (200, 200, vr, ar, eta, 100, v1, 2, vn, an,
                                       10, h, 4, 2, 1, target) + dims


def rows():
    used = 0
    for row in fixtures():
        yield row
        used += 1
    # Hash a counter for varied full-range columns. Also exhaust both geometry grids.
    for i in range(COUNT - used):
        digest = hashlib.shake_256(struct.pack("<I", i)).digest(38)
        row = [1 + word % cap for word, cap in zip(struct.unpack("<19H", digest), LIMITS)]
        if i < 80000:
            row[10:14] = (i % 100 + 1, i // 100 % 100 + 1,
                          i // 10000 % 4 + 1, i // 40000 + 1)
        if i < 8000:
            row[16:19] = (i % 20 + 1, i // 20 % 20 + 1, i // 400 + 1)
        yield tuple(row)


def attainable(mask):
    # A passing margin or Caine test forces Mr > Mc, so one neck edge must rise.
    return (not (mask & 3 and not mask & 48)
            and mask & 192 != 192
            and (not mask & 1024 or bool(mask & 512)))


def batch():
    data = bytearray(struct.pack("<8sI", b"CHVOR001", COUNT))
    columns = [bytearray() for _ in range(len(LIMITS) + 1)]
    pack = struct.Struct("<I").pack
    seen = set()
    for row in rows():
        answer = verdict(row)
        seen.add(answer)
        for col, value in zip(columns, row + (answer,)):
            col.extend(pack(value))
    for col in columns:
        require(len(col) == 4 * COUNT, "batch length")
        data.extend(col)
    require(seen == {m for m in range(2048) if attainable(m)}, "mask coverage")
    report = dict(rows=COUNT, masks=len(seen), sha256=hashlib.sha256(data).hexdigest(),
                  column_maxima=LIMITS, first_masks=[verdict(r) for r in list(fixtures())[:13]])
    return data, report


def encode(obj):
    return (json.dumps(obj, sort_keys=True, indent=2, default=str) + "\n").encode("ascii")


def manifest(files):
    return "".join(f"{hashlib.sha256(files[name]).hexdigest()}  {name}\n"
                   for name in sorted(files)).encode("ascii")


def records(report):
    objects = proofs()
    objects["batch"] = report
    files = {f"certificates/{name}.json": encode(obj) for name, obj in objects.items()}
    files["SHA256SUMS"] = manifest(files)
    return files


def check(files):
    for name, expected in files.items():
        with open(name, "rb") as stream:
            require(stream.read() == expected, "content differs in " + name)


if __name__ == "__main__":
    _, summary = batch()
    check(records(summary))
    print("Verified six certificates and SHA256SUMS", summary["sha256"])
