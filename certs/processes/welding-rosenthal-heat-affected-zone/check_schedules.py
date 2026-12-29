"""Check the integer thresholds and quantify sensitivity to replacing π."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import schedules


def thermo(row, numerator, denominator):
    p, e, v, k, base, critical, limit, low, high = row[:9]
    heat = 10 * p * e * denominator
    loss = 2 * numerator * k * v
    time_den = loss * (500 - base) * (800 - base)
    return (int(loss * (critical - base)**2 > heat * limit)
            | (int(300 * heat < time_den * low) << 1)
            | (int(300 * heat > time_den * high) << 2))


def check():
    changes = []
    words = set()
    count = 0
    for row in schedules.schedules():
        power, speed, h, t, w, d, floor, key = row[9:]
        word = thermo(row, 355, 113)
        word |= 8 * (power * 10**6 < floor * speed * h * t)
        word |= 16 * (w < h) | 32 * (d < t)
        word |= 64 * (power**2 > speed * key**2)
        rational_word, true_word = schedules.words(row)
        if rational_word != word:
            raise ValueError(f"oracle disagreement on row {count + 1}")
        words.add(word)
        # Each of the three thermal predicates is monotone in the coefficient.
        lo = thermo(row, 103993, 33102)
        hi = thermo(row, 104348, 33215)
        if lo != hi or (word & ~7 | lo) != true_word:
            raise ValueError("pi enclosure too wide")
        if lo != word & 7:
            changes.append((count + 1, word & 7, lo))
        count += 1
    if count != 32771 or words != {i for i in range(128) if i & 6 != 6}:
        raise ValueError("fixture lost coverage")
    if changes != [(2, 0, 4)]:
        raise ValueError(f"changed sensitivity to pi: {changes}")
    print("All 32771 integer schedules agree with Fraction. True pi changes only row 2 (upper time).")


if __name__ == "__main__":
    check()
