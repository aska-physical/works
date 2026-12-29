"""Spur gear stresses, a binary32 false pass and an ideal planetary stage."""

from fractions import Fraction as Q


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def _stress():
    # N, mm, MPa. J is the bending geometry factor, distinct from Lewis Y.
    b, m, z1, z2 = 24, 3, 24, 72
    y, j, ze = Q(5, 16), Q(9, 32), 180
    s, c = Q(5, 13), Q(12, 13)
    factors = {"Ko": "5/4", "Kv": "9/8", "Ks": "1", "KH": "6/5", "KB": "1"}
    k = Q(1)
    for factor in factors.values():
        k *= Q(factor)
    u, d1 = Q(z2, z1), m * z1
    rows = []
    for w in (2160, 8640):
        lewis = w / (b * m * y)
        bending = w * k / (b * m * j)
        h2 = ze**2 * Q(w, b * d1) * (u + 1) / u * 2 / (2 * s * c)
        rows.append({"Wt": w, "lewis": str(lewis), "modified": str(bending),
                     "contact_squared": str(h2)})
    return {"b": b, "m": m, "z1": z1, "z2": z2, "Y": str(y), "J": str(j),
            "ZE": ze, "sin": str(s), "cos": str(c), "bending_factors": factors,
            "modified_over_lewis": str(k * y / j), "loads": rows}


def _verify_stress(data):
    b, m, p, g, ze = (data[key] for key in ("b", "m", "z1", "z2", "ZE"))
    require(all(type(n) is int and n > 0 for n in (b, m, p, g, ze)), "invalid gear")
    s, c, y, j = (Q(data[key]) for key in ("sin", "cos", "Y", "J"))
    require(min(s, c, y, j) > 0 and s*s + c*c == 1, "angle or form factor")
    ko, kv, ks, kh, kb = (Q(data["bending_factors"][key])
                          for key in ("Ko", "Kv", "Ks", "KH", "KB"))
    require(min(ko, kv, ks, kh, kb) > 0, "service factor")
    k = ko * kv * ks * kh * kb
    scale = Q(data["modified_over_lewis"])
    require(scale * j == k * y, "modified stress scale")
    for row in data["loads"]:
        w, root, adjusted, h2 = (Q(row[key]) for key in
                                ("Wt", "lewis", "modified", "contact_squared"))
        require(w > 0 and root * b * m * y == w, "Lewis equilibrium")
        require(adjusted == scale * root, "modified bending")
        # Cancel sin(2a) = 2 sin(a) cos(a) and clear the ratio g/p.
        require(h2 * b * m * p * g * s * c == ze**2 * w * (p + g), "pitting")
    low, high = data["loads"]
    for key in ("Wt", "lewis", "modified", "contact_squared"):
        require(Q(high[key]) == 4 * Q(low[key]), "load sensitivity")
    require(Q(low["contact_squared"]) == 390**2 and
            Q(high["contact_squared"]) == 780**2, "positive contact roots")


def _encode(x):
    """Nearest binary32 word, ties to even, for positive normal witnesses."""
    require(x > 0, "positive operand required")
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    if x < Q(2)**exponent:
        exponent -= 1
    require(-126 <= exponent <= 127, "normal range")
    significand = round(x * Q(2)**(23 - exponent))
    # Adding the implicit bit to the biased exponent also handles a carry.
    word = ((exponent + 126) << 23) + significand
    require(word < 0x7f800000, "overflow")
    return word


def _decode(word):
    biased, fraction = divmod(word, 1 << 23)
    require(1 <= biased <= 254, "expected a positive normal word")
    return ((1 << 23) + fraction) * Q(2)**(biased - 150)


def _boundary():
    # Each operand is itself binary32. Only the operations introduce error.
    b, m, y, w, limit = 29, 3, Q(3187671, 8388608), 6612, 200
    trace = {}

    def store(key, x):
        word = _encode(Q(x))
        trace[key] = f"{word:08x}"
        return _decode(word)

    inputs = {"b": b, "m": m, "Y": str(y), "Wt": w, "allowable": limit}
    for key, x in inputs.items():
        store(key, x)
    area = store("area", b * m)
    section = store("section", area * y)
    stress = store("stress", w / section)
    safety = store("safety", limit / stress)
    return {"inputs": inputs, "words": trace, "binary32": str(safety),
            "exact": str(limit * b * m * y / w)}


def _verify_boundary(data):
    # Certify nearestness independently of the encoder. The strict midpoint
    # inequalities also exclude a tie at every intermediate operation.
    def check_word(key, target):
        word = int(data["words"][key], 16)
        value = _decode(word)
        require(_decode(word - 1) + value < 2 * target < value + _decode(word + 1),
                "wrong binary32 rounding at " + key)
        return value

    for key, x in data["inputs"].items():
        require(check_word(key, Q(x)) == Q(x), "inexact input")
    b, m, y, w, limit = (Q(data["inputs"][key])
                         for key in ("b", "m", "Y", "Wt", "allowable"))
    area = check_word("area", b * m)
    section = check_word("section", area * y)
    stress = check_word("stress", w / section)
    rounded = check_word("safety", limit / stress)
    exact = Q(data["exact"])
    require(exact * w == limit * b * m * y, "exact safety factor")
    require(exact < 1 < rounded == Q(data["binary32"]), "strict false pass")


def _planetary():
    # Unit module and unit addendum coefficient throughout the two layouts.
    s, p, r = 25, 20, 65
    radius = Q(s + p, 2)
    layouts = []
    for n, sin_squared in ((3, Q(3, 4)), (4, Q(1, 2))):
        chord_squared = 4 * radius**2 * sin_squared
        layouts.append({"planets": n, "chord_squared": str(chord_squared),
                        "phase_error_pitches": str(Q((s + r) % n, n)),
                        "can_phase": (s + r) % n == 0})
    ws, wr = 19, 1
    wc = Q(s * ws + r * wr, s + r)
    wp = wc - Q(s, p) * (ws - wc)
    speeds = [ws, wr, wc]
    torques = [s, r, -s - r]
    powers = [str(w * t) for w, t in zip(speeds, torques)]
    return {"sun": s, "planet": p, "ring": r, "layouts": layouts,
            "planet_speed": str(wp), "willis": str(-Q(r, s)),
            "ports": {"speed": list(map(str, speeds)), "torque": torques,
                      "power": powers}}


def _verify_planetary(data):
    s, p, r = (data[key] for key in ("sun", "planet", "ring"))
    require(all(type(z) is int and z > 0 for z in (s, p, r)), "tooth counts")
    require(s + p == r - p, "coaxiality")
    triangle, square = data["layouts"]
    for layout, n, cos_angle in ((triangle, 3, Q(-1, 2)), (square, 4, Q(0))):
        require(layout["planets"] == n, "planet count")
        # Cosine rule for neighbouring centres. Tip clearance and correct
        # meshing phase are separate requirements.
        d2 = Q(layout["chord_squared"])
        require(d2 == (s + p)**2 * (1 - cos_angle) / 2 > (p + 2)**2,
                "planet tip clearance")
        phase = Q(s + r, n)
        error = Q(layout["phase_error_pitches"])
        require(error == phase - int(phase), "phase error")
        require(layout["can_phase"] is (phase.denominator == 1), "indexing")
    require(triangle["can_phase"] and Q(square["phase_error_pitches"]) == Q(1, 2),
            "missing half-pitch obstruction")

    ports = data["ports"]  # ordered sun, ring, carrier
    ws, wr, wc = map(Q, ports["speed"])
    wp = Q(data["planet_speed"])
    require(wr != wc, "locked relative motion")
    require(s * (ws - wc) == -p * (wp - wc), "external mesh")
    require(r * (wr - wc) == p * (wp - wc), "internal mesh")
    require((ws - wc) / (wr - wc) == Q(data["willis"]) == -Q(r, s), "Willis")
    ts, tr, tc = map(Q, ports["torque"])
    require(ts != 0 and ts + tr + tc == 0, "torque balance")
    powers = list(map(Q, ports["power"]))
    require(powers == [ts * ws, tr * wr, tc * wc], "shaft powers")
    require(sum(powers) == 0, "lossless power balance")


def build():
    return {"stress": _stress(), "binary32": _boundary(), "planetary": _planetary()}


def verify(data):
    _verify_stress(data["stress"])
    _verify_boundary(data["binary32"])
    _verify_planetary(data["planetary"])


def invalid_tests():
    cases = (
        (("stress", "z1"), 0),
        (("stress", "cos"), "5/13"),
        (("stress", "bending_factors", "Kv"), "0"),
        (("stress", "loads", 0, "lewis"), "95"),
        (("stress", "loads", 1, "modified"), "384"),
        (("stress", "loads", 1, "contact_squared"), "304200"),
        (("binary32", "words", "section"), "42043d70"),
        (("binary32", "words", "safety"), "3f800000"),
        (("binary32", "exact"), "1"),
        (("planetary", "ring"), 64),
        (("planetary", "layouts", 1, "can_phase"), True),
        (("planetary", "layouts", 0, "chord_squared"), "484"),
        (("planetary", "planet_speed"), "41/4"),
        (("planetary", "ports", "speed"), ["6", "6", "6"]),
        (("planetary", "ports", "torque"), [25, 65, -89]),
        (("planetary", "ports", "power"), ["475", "65", "-539"]),
    )
    for path, replacement in cases:
        data = build()
        obj = data
        for key in path[:-1]:
            obj = obj[key]
        obj[path[-1]] = replacement
        try:
            verify(data)
        except ValueError:
            continue
        raise RuntimeError("accepted invalid fixture " + str(path))

    # Consistent per-port powers, balanced torque, but non-zero net power.
    data = build()
    ports = data["planetary"]["ports"]
    ports.update(torque=[26, 64, -90], power=["494", "64", "-540"])
    try:
        verify(data)
    except ValueError:
        return len(cases) + 1
    raise RuntimeError("accepted unbalanced power")
