"""A finite binary32 inversion experiment, entirely in rational arithmetic.

Each elementary result is rounded to nearest, ties to even. Subnormals are
retained. Zero has a single encoding here, since no operation uses its sign.
Overflow and a zero pivot are errors. There are no fused operations.
"""

from fractions import Fraction as Q

from clt import Material, Ply, assemble, identity, inverse, matvec, multiply, recover, require


def _pow2(e):
    return Q(1 << max(e, 0), 1 << max(-e, 0))


def _nearest(x):
    """Round on the lattice for this binade, allowing a carry into the next."""
    require(type(x) in (int, Q), "expected an exact operand")
    if not x:
        return Q(0)
    a = abs(x)
    e = a.numerator.bit_length() - a.denominator.bit_length()
    if a < _pow2(e):
        e -= 1
    unit = _pow2(max(-126, e) - 23)
    y = a / unit
    n, r = divmod(y.numerator, y.denominator)
    if 2 * r > y.denominator or (2 * r == y.denominator and n % 2):
        n += 1
    rounded = n * unit
    require(rounded < 1 << 128, "binary32 overflow")
    return -rounded if x < 0 else rounded


def _units(word):
    """Positive magnitude in units of 2^-149, with a sentinel at 2^128."""
    exponent, fraction = divmod(word, 1 << 23)
    if not exponent:
        return fraction
    return ((1 << 23) + fraction) << (exponent - 1)


def _word(x):
    """Independently bisect bit patterns and compare exact midpoint distances."""
    require(type(x) in (int, Q), "expected an exact operand")
    target, scale = abs(x.numerator) << 149, x.denominator
    lo, hi = 0, 0x7f800000
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if _units(mid) * scale <= target:
            lo = mid
        else:
            hi = mid
    excess = 2 * target - (_units(lo) + _units(hi)) * scale
    bits = hi if excess > 0 or (excess == 0 and lo & 1) else lo
    require(bits < 0x7f800000, "binary32 overflow")
    return bits | (1 << 31) if x < 0 and bits else bits


def _replay(x):
    word = _word(x)
    value = Q(_units(word & 0x7fffffff), 1 << 149)
    return -value if word >> 31 else value


def _boundaries():
    tiny = _pow2(-149)
    largest = (1 << 128) - (1 << 104)
    cases = [
        (0, 0), (-tiny / 2, 0), (tiny, 1), (3 * tiny / 2, 2),
        (_pow2(-126) - tiny, 0x007fffff),
        (_pow2(-126) - tiny / 2, 0x00800000),
        (1 - _pow2(-25), 0x3f800000),
        (1 + _pow2(-24), 0x3f800000),
        (-1 - 3 * _pow2(-24), 0xbf800002),
        (2 - _pow2(-24), 0x40000000),
        (largest + (1 << 103) - 1, 0x7f7fffff),
    ]
    for x, word in cases:
        require(_word(x) == word and _nearest(x) == _replay(x), "rounding boundary")
    for rounding in (_nearest, _replay):
        try:
            rounding(largest + (1 << 103))
        except ValueError as exc:
            require(str(exc) == "binary32 overflow", "unexpected overflow error")
        else:
            raise ValueError("overflow midpoint accepted")


def _invert(matrix, rnd):
    """Gauss–Jordan with partial pivoting, breaking ties by first row."""
    work = [[rnd(v) for v in row] + eye for row, eye in zip(matrix, identity(6))]
    for j in range(6):
        pivot = max(range(j, 6), key=lambda i: abs(work[i][j]))
        work[j], work[pivot] = work[pivot], work[j]
        d = work[j][j]
        require(d != 0, "zero pivot in rounded inverse")
        work[j] = [rnd(v / d) for v in work[j]]
        for i in range(6):
            if i != j:
                factor = work[i][j]
                work[i] = [rnd(a - rnd(factor * b)) for a, b in zip(work[i], work[j])]
    require([row[:6] for row in work] == identity(6), "elimination failed")
    return [row[6:] for row in work]


def _dot(row, load, rnd):
    out = Q(0)
    for a, b in zip(row, load):
        out = rnd(out + rnd(a * rnd(b)))
    return out


def _norm(matrix):
    return max(sum(map(abs, row)) for row in matrix)


def _difference(a, b):
    return [x - y for x, y in zip(a, b)]


def _experiment(rnd):
    # Illustrative unidirectional carbon–epoxy data, in MPa, mm and K.
    material = Material(240000, 8000, Q(7, 25), 4500, Q(-1, 2000000), Q(32, 1000000))
    require(material.e1 >= 20 * material.e2, "modulus ratio too small")
    angles = [0, 45, 90]
    thickness, delta_t = Q(3, 200), -150
    stack = [Ply(material, angle, thickness) for angle in angles]
    k, load = assemble(stack, delta_t)
    exact = inverse(k)
    require(multiply(k, exact) == multiply(exact, k) == identity(6), "exact inverse")
    rounded = _invert(k, rnd)
    residual = [_difference(row, eye) for row, eye in zip(multiply(k, rounded), identity(6))]
    error = [_difference(r, e) for r, e in zip(rounded, exact)]

    # Exact recovery at the bottom surface isolates the effects of rounding
    # the inverse alone, then rounding the thermal load and dot products too.
    def stress(state):
        return list(recover(stack[0], -len(stack) * thickness / 2, state, delta_t))

    reference = stress(matvec(exact, load))
    from_inverse = stress(matvec(rounded, load))
    from_solve = stress([_dot(row, load, rnd) for row in rounded])
    return {
        "material": vars(material),
        "angles_deg": angles,
        "ply_thickness_mm": thickness,
        "temperature_change_K": delta_t,
        "abd": k,
        "thermal_resultants": load,
        "condition_inf_mm": _norm(k) * _norm(exact),
        "inverse_exact": exact,
        "inverse_binary32_words": [[_word(x) for x in row] for row in rounded],
        "inverse_error_inf": _norm(error),
        "residual_inf": _norm(residual),
        "bottom_stress_MPa": reference,
        "inverse_stress_error_MPa": _difference(from_inverse, reference),
        "solve_stress_error_MPa": _difference(from_solve, reference),
    }


def witness():
    return _experiment(_nearest)


def verify(record):
    _boundaries()
    require(record == _experiment(_replay), "binary32 replay mismatch")
    require(157509 < record["condition_inf_mm"] < 157510, "condition number")
    require(record["inverse_error_inf"] > 0 and record["residual_inf"] > 0,
            "no inversion drift")
    words = record["inverse_binary32_words"]
    require(words[0][1] != words[1][0], "expected a loss of symmetry")
    inverse_pa = record["inverse_stress_error_MPa"][0] * 1000000
    solve_pa = record["solve_stress_error_MPa"][0] * 1000000
    require(-22 < inverse_pa < -21 and -37 < solve_pa < -36, "longitudinal stress drift")
