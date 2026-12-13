"""A binary32 counterexample for the m = 4 Paris integral.

All quantities are rational. The life coefficient includes the units and
the constant loading terms. Round each operation to nearest, ties to even.
Only positive normal operands and exact zero occur in this example.
"""

from fractions import Fraction


def _round_bits(value):
    """Encode a rational by rounding its 24-bit significand with integers."""
    if value == 0:
        return 0
    if value < Fraction(1, 1 << 126) or value >= 1 << 128:
        raise ValueError("outside the normal range")
    exponent = value.numerator.bit_length() - value.denominator.bit_length()
    if value < Fraction(2) ** exponent:
        exponent -= 1
    scaled = value * Fraction(2) ** (23 - exponent)
    mantissa, remainder = divmod(scaled.numerator, scaled.denominator)
    if 2 * remainder > scaled.denominator or (
        2 * remainder == scaled.denominator and mantissa % 2
    ):
        mantissa += 1
    # Subtract the implicit leading one. Addition carries into the exponent
    # when rounding pushes the significand up to the next power of two.
    bits = ((exponent + 126) << 23) + mantissa
    if bits >= 0x7F800000:
        raise ValueError("rounded result overflows")
    return bits


def _value(bits):
    if bits == 0:
        return Fraction(0)
    exponent, fraction = divmod(bits, 1 << 23)
    if not 1 <= exponent <= 254:
        raise ValueError("expected a positive normal binary32 number")
    return ((1 << 23) + fraction) * Fraction(2) ** (exponent - 150)


def generate():
    """Return the input words and the result after every rounded operation."""
    a0 = 2 - Fraction(1, 1 << 22)
    ac = 2 - Fraction(1, 1 << 23)
    scale = 1 << 25
    first = _round_bits(1 / a0)
    last = _round_bits(1 / ac)
    naive = _round_bits(_value(first) - _value(last))
    gap = _round_bits(ac - a0)
    product = _round_bits(a0 * ac)
    stable = _round_bits(_value(gap) / _value(product))
    exact = (ac - a0) / (a0 * ac)
    return {
        "a0_bits": _round_bits(a0),
        "ac_bits": _round_bits(ac),
        "cycle_coefficient": scale,
        "reciprocal_a0_bits": first,
        "reciprocal_ac_bits": last,
        "difference_bits": naive,
        "naive_cycles_bits": _round_bits(scale * _value(naive)),
        "gap_bits": gap,
        "product_bits": product,
        "rearranged_difference_bits": stable,
        "rearranged_cycles_bits": _round_bits(scale * _value(stable)),
        "exact_difference": str(exact),
        "exact_cycles": str(scale * exact),
    }


def _check_cell(bits, target):
    """Check the two midpoint inequalities independently of the encoder."""
    if target == 0 and bits == 0:
        return Fraction(0)
    if not 0x00800000 < bits < 0x7F7FFFFF:
        raise ValueError("expected a normal result with two normal neighbours")
    centre = _value(bits)
    left = _value(bits - 1) + centre
    right = centre + _value(bits + 1)
    twice = 2 * target
    if not left <= twice <= right or (bits % 2 and twice in (left, right)):
        raise ValueError("exact value outside the claimed rounding cell")
    return centre


def verify(data):
    """Certify complete cancellation and correct rounding after rearrangement."""
    integers = {
        "a0_bits", "ac_bits", "cycle_coefficient",
        "reciprocal_a0_bits", "reciprocal_ac_bits", "difference_bits",
        "naive_cycles_bits", "gap_bits", "product_bits",
        "rearranged_difference_bits", "rearranged_cycles_bits",
    }
    rationals = {"exact_difference", "exact_cycles"}
    if type(data) is not dict or set(data) != integers | rationals:
        raise ValueError("unexpected binary32 fields")
    if any(type(data[k]) is not int for k in integers) or any(
        type(data[k]) is not str for k in rationals
    ):
        raise ValueError("invalid binary32 field type")

    lo, hi = data["a0_bits"], data["ac_bits"]
    scale = data["cycle_coefficient"]
    if lo != 0x3FFFFFFE or hi != lo + 1 or scale != 33554432:
        raise ValueError("unexpected input words or life coefficient")
    a0, ac = _value(lo), _value(hi)
    first = _check_cell(data["reciprocal_a0_bits"], 1 / a0)
    last = _check_cell(data["reciprocal_ac_bits"], 1 / ac)
    naive = _check_cell(data["difference_bits"], first - last)
    cycles = _check_cell(data["naive_cycles_bits"], scale * naive)
    exact = 1 / a0 - 1 / ac
    if first != last or cycles != 0 or scale * exact <= 1:
        raise ValueError("failed to demonstrate total loss of remaining life")
    if data["exact_difference"] != str(exact) or data["exact_cycles"] != str(scale * exact):
        raise ValueError("incorrect rational life")

    gap = _check_cell(data["gap_bits"], ac - a0)
    product = _check_cell(data["product_bits"], a0 * ac)
    stable = _check_cell(data["rearranged_difference_bits"], gap / product)
    _check_cell(data["rearranged_cycles_bits"], scale * stable)
    _check_cell(data["rearranged_difference_bits"], exact)
    _check_cell(data["rearranged_cycles_bits"], scale * exact)
