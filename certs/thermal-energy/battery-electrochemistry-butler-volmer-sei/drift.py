"""Coulomb counting with round-to-nearest, ties-to-even binary32 additions.

The input step 1/2,000,000 lies in [2^-21, 2^-20). One tick of 2^-44
therefore represents its least significant bit. All subsequent additions
of the rounded step to the rounded state are exact in ticks before rounding.
Only positive normal values in the ranges of this experiment are needed.
"""

from fractions import Fraction


TICKS = 1 << 44


def _nearest(n, d):
    q, r = divmod(n, d)
    return q + int(2 * r > d or (2 * r == d and q % 2 == 1))


def _round_sum(ticks):
    spacing = 1 << (ticks.bit_length() - 24)
    return spacing * _nearest(ticks, spacing)


def _word(ticks):
    shift = ticks.bit_length() - 24
    significand, remainder = divmod(ticks, 1 << shift)
    exponent = shift + 23 - 44 + 127
    if remainder or not 1 <= exponent <= 254:
        raise ValueError("unrepresentable normal value")
    return (exponent << 23) | (significand - (1 << 23))


def generate():
    """Accumulate a 1.8 A charge in 1 ms intervals in a 1 Ah cell."""
    capacity = 3_600_000_000  # microampere-seconds
    increment = 1_800
    steps = 100_000
    charge = capacity * 15 // 32
    state = TICKS * 15 // 32
    delta = _nearest(increment * TICKS, capacity)
    half = TICKS // 2

    # Halfway cases above 1/2 and a carry into the new exponent from below.
    unit = 1 << 20
    if (_round_sum(half + unit // 2) != half
            or _round_sum(half + 3 * unit // 2) != half + 2 * unit
            or _round_sum(half - unit // 4) != half):
        raise ValueError("incorrect tie handling")

    crossing = 0
    for i in range(1, steps + 1):
        charge += increment
        previous = state
        state = _round_sum(previous + delta)
        if previous < half <= state:
            crossing = i
            before, at = previous, state
        elif crossing and i == crossing + 1:
            after = state
    if not 0 < crossing < steps:
        raise ValueError("missing exponent transition")

    exact = Fraction(charge, capacity)
    rounded = Fraction(state, TICKS)
    return {
        "capacity_uAs": capacity,
        "start_soc": "15/32",
        "charge_per_step_uAs": increment,
        "steps": steps,
        "increment_word": _word(delta),
        "crossing_step": crossing,
        "before_crossing_word": _word(before),
        "crossing_word": _word(at),
        "after_crossing_word": _word(after),
        "final_charge_uAs": charge,
        "final_word": _word(state),
        "exact_soc": str(exact),
        "rounded_soc": str(rounded),
        "drift": str(rounded - exact),
    }


def verify(record):
    """Prove both constant-stride runs and the single change of spacing."""
    if type(record) is not dict:
        raise ValueError("expected a drift record")
    word = record.get("increment_word")
    n = record.get("crossing_step")
    if type(word) is not int or word >> 23 != 106:
        raise ValueError("incorrect step exponent")
    if type(n) is not int or not 0 < n < 100_000:
        raise ValueError("invalid crossing index")

    # Decode the input word and prove strict inclusion in its rounding cell.
    delta = (1 << 23) + word % (1 << 23)
    if abs(delta * 2_000_000 - (1 << 44)) >= 1_000_000:
        raise ValueError("incorrectly rounded increment")

    # The state advances 17 ulps below 1/2 and 8 above. The unrounded
    # crossing must lie between unequal midpoints about the word for 1/2.
    low, high = 1 << 19, 1 << 20
    if 2 * abs(delta - 17 * low) >= low or 2 * abs(delta - 8 * high) >= high:
        raise ValueError("invalid addition stride")
    gap = (1 << 39) - (n - 1) * 17 * low  # distance from 15/32 to 1/2, less prior steps
    if gap <= 0 or not -low < 2 * (delta - gap) < high:
        raise ValueError("incorrect transition at half charge")
    tail = (100_000 - n) * 8
    if tail >= 1 << 23:
        raise ValueError("second exponent transition")

    midpoint = 126 << 23
    exact = Fraction(15, 32) + Fraction(100_000, 2_000_000)
    rounded = Fraction(1, 2) + Fraction(tail, 1 << 24)
    expected = {
        "capacity_uAs": 3_600_000_000,
        "start_soc": "15/32",
        "charge_per_step_uAs": 1_800,
        "steps": 100_000,
        "increment_word": word,
        "crossing_step": n,
        "before_crossing_word": midpoint - gap // low,
        "crossing_word": midpoint,
        "after_crossing_word": midpoint + 8,
        "final_charge_uAs": 1_687_500_000 + 100_000 * 1_800,
        "final_word": midpoint + tail,
        "exact_soc": str(exact),
        "rounded_soc": str(rounded),
        "drift": str(rounded - exact),
    }
    if rounded >= exact or record.keys() != expected.keys():
        raise ValueError("invalid drift witness")
    for key, value in expected.items():
        if type(record[key]) is not type(value) or record[key] != value:
            raise ValueError(f"incorrect drift field {key}")


if __name__ == "__main__":
    verify(generate())
