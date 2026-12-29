"""An absorbed Prony term and a failed compliance identity, with no host rounding."""

from fractions import Fraction as Q


def _round32(x):
    """Round a non-negative rational to finite binary32, nearest with ties to even."""
    x = Q(x)
    if x < 0:
        raise ValueError("expected a non-negative operand")
    if not x:
        return x
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    if x < Q(2) ** exponent:
        exponent -= 1
    step = Q(2) ** max(-149, exponent - 23)
    units = x / step
    n, rem = divmod(units.numerator, units.denominator)
    if 2 * rem > units.denominator or (2 * rem == units.denominator and n % 2):
        n += 1
    if n * step >= 2**128:
        raise ValueError("binary32 overflow")
    return n * step


def _evaluate(rnd):
    """Use the same operation order for the rational and rounded readings."""
    omega = rnd(Q(3, 512))
    storage, loss = rnd(1), rnd(0)
    terms = []
    for weight, tau in ((100000, 1), (1, Q(1, 512))):
        x = rnd(omega * rnd(tau))
        square = rnd(x * x)
        divisor = rnd(1 + square)
        elastic = rnd(rnd(weight * square) / divisor)
        viscous = rnd(rnd(weight * x) / divisor)
        terms.append(str(viscous))
        storage = rnd(storage + elastic)
        loss = rnd(loss + viscous)
    norm = rnd(rnd(storage * storage) + rnd(loss * loss))
    jp, jpp = rnd(storage / norm), rnd(loss / norm)
    dot = rnd(rnd(jp * storage) + rnd(jpp * loss))
    return {
        "strong_loss": terms[0], "weak_loss": terms[1],
        "storage": str(storage), "loss": str(loss),
        "compliance_storage": str(jp), "compliance_loss": str(jpp),
        "dot": str(dot),
    }


def generate():
    exact = _evaluate(Q)
    return {
        "equilibrium": "1",
        "omega": "3/512",
        "branches": [["100000", "1"], ["1", "1/512"]],
        "exact": exact,
        "rounded": _evaluate(_round32),
        "once_rounded_loss": str(_round32(Q(exact["loss"]))),
    }


def _decode(bits):
    """Value of a non-negative finite binary32 bit pattern."""
    exponent, fraction = divmod(bits, 1 << 23)
    if not exponent:
        return Q(fraction, 1 << 149)
    return ((1 << 23) + fraction) * Q(2) ** (exponent - 150)


def _nearest(x):
    """Independent verifier for the witness, by ordered bit-pattern search."""
    lo, hi = 0, 0x7F7FFFFF
    if not 0 <= x <= _decode(hi):
        raise ValueError("operand outside witness range")
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if _decode(mid) <= x:
            lo = mid
        else:
            hi = mid
    return _decode(min((lo, hi), key=lambda b: (abs(_decode(b) - x), b % 2)))


def _check_rounding():
    tiny, step = Q(1, 2**149), Q(1, 2**23)
    for value, expected in (
        (tiny / 2, 0),
        (3 * tiny / 2, 2 * tiny),
        ((2**23) * tiny - tiny / 2, (2**23) * tiny),
        (1 + step / 2, 1),
        (1 + 3 * step / 2, 1 + 2 * step),
        (2 - step / 2, 2),
    ):
        if _round32(value) != expected or _nearest(value) != expected:
            raise ValueError("incorrect binary32 midpoint")


def verify(record):
    """Reconstruct each field independently and test both effects of rounding."""
    _check_rounding()
    if not isinstance(record, dict) or set(record) != {
        "equilibrium", "omega", "branches", "exact", "rounded", "once_rounded_loss"
    }:
        raise ValueError("invalid binary32 record")
    if (record["equilibrium"], record["omega"], record["branches"]) != (
        "1", "3/512", [["100000", "1"], ["1", "1/512"]]
    ):
        raise ValueError("unexpected spectrum")

    # All inputs are dyadic and exactly representable. Reconstruct both branches
    # directly from the two reduced frequencies rather than replaying the loop.
    x, y = Q(3, 512), Q(3, 262144)
    for name, r in (("exact", Q), ("rounded", _nearest)):
        a, b = r(x**2), r(y**2)
        da, db = r(1 + a), r(1 + b)
        strong, weak = r(r(100000 * x) / da), r(y / db)
        s = r(r(1 + r(r(100000 * a) / da)) + r(b / db))
        loss = r(strong + weak)
        norm = r(r(s**2) + r(loss**2))
        jp, jpp = r(s / norm), r(loss / norm)
        dot = r(r(s * jp) + r(loss * jpp))
        if record[name] != {
            "strong_loss": str(strong), "weak_loss": str(weak),
            "storage": str(s), "loss": str(loss),
            "compliance_storage": str(jp), "compliance_loss": str(jpp),
            "dot": str(dot),
        }:
            raise ValueError(f"incorrect {name} DMA or compliance")
        if name == "exact":
            if not (loss > strong > 0 and dot == 1):
                raise ValueError("invalid rational baseline")
            once = _nearest(loss)
            if record["once_rounded_loss"] != str(once):
                raise ValueError("incorrect single rounding")
        elif not (weak > 0 and loss == strong and once - loss == Q(1, 16384)
                  and dot == 1 - Q(1, 2**24)):
            raise ValueError("missing absorption or compliance defect")
