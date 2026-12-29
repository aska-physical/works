"""Check committed data against constitutive equations without the generator."""

from fractions import Fraction as Q
import json
from math import prod
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import binary32
from proofs import prove
from specimens import BOUNDS, FREQUENCIES, SIGNED, SOLIDS, SPECTRA


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), "duplicate key")
    return result


def reject_number(value):
    raise ValueError(f"expected a canonical rational string, got {value}")


def read(name):
    return json.loads((ROOT / "certificates" / name).read_bytes(),
                      object_pairs_hook=unique, parse_float=reject_number,
                      parse_constant=reject_number, parse_int=reject_number)


def fields(row, names):
    require(type(row) is dict and set(row) == set(names.split()), f"expected {names}")


def items(values, n):
    require(type(values) is list and len(values) == n, f"expected {n} entries")
    return values


def number(text):
    require(type(text) is str, "expected a rational")
    value = Q(text)
    require(str(value) == text, "non-canonical fraction")
    return value


def pair(values):
    return tuple(map(number, items(values, 2)))


def check_solid(table, inputs):
    fields(table, "equilibrium spring tau viscosity tangent_peak above_bound rows")
    a, b, tau, eta = (number(table[k]) for k in ("equilibrium", "spring", "tau", "viscosity"))
    require((a, b, tau, eta) == inputs and min(inputs) > 0, "solid parameters")
    w_star, height = pair(table["tangent_peak"])
    r, g0 = w_star*tau, a+b
    require(0 < r < 1 and g0*r*r == a, "incorrect peak frequency")
    require(height > 0 and 4*a*g0*height**2 == b**2, "incorrect peak height")

    for trial, bound in zip(items(table["above_bound"], len(BOUNDS)), BOUNDS):
        fields(trial, "bound omega loss")
        w, loss = number(trial["omega"]), number(trial["loss"])
        require(number(trial["bound"]) == bound and eta*w == loss == bound+b > bound,
                "Kelvin-Voigt bound witness")

    frequencies = sorted({*FREQUENCIES, w_star, 1/tau})
    for row, w in zip(items(table["rows"], len(frequencies)), frequencies):
        fields(row, "omega maxwell kelvin zener tangent")
        require(number(row["omega"]) == w, "frequency grid")
        x = w * tau
        m, n = pair(row["maxwell"])
        require(m == x*n and n + x*m == b*x, "Maxwell constitutive equation")
        require(0 <= m <= b*x*x and 0 <= n <= b/2, "Maxwell bounds")
        require((n == b/2) == (x == 1), "Maxwell peak")
        require((m == n) == (x in (0, 1)), "Maxwell crossover")
        require(pair(row["kelvin"]) == (b, eta*w), "Kelvin-Voigt constitutive equation")
        s, l = pair(row["zener"])
        tangent = number(row["tangent"])
        require(s == a+m and l == n and a <= s < g0, "Zener modulus")
        require(s*tangent == l and 0 <= tangent <= height, "loss tangent")
        require((tangent == height) == (w == w_star), "shifted peak")


def material(table, expected):
    a, branches, amplitude = expected
    require(number(table["equilibrium"]) == a and a >= 0, "equilibrium modulus")
    terms = tuple(map(pair, items(table["branches"], len(branches))))
    require(terms == branches and all(t > 0 for _, t in terms), "Prony branches")
    require(number(table["amplitude"]) == amplitude and amplitude >= 0, "strain")


def check_sum(row, a, branches, amplitude, w):
    # Clear the common denominator independently of the termwise division.
    ratios = [(g, Q(w*t).numerator, Q(w*t).denominator) for g, t in branches]
    d = prod(u*u + v*v for _, u, v in ratios)
    elastic, viscous = a*d, 0
    for g, u, v in ratios:
        factor = d // (u*u + v*v)
        elastic += factor*g*u*u
        viscous += factor*g*u*v
    s, l = pair(row["modulus"])
    require(number(row["omega"]) == w and (s*d, l*d) == (elastic, viscous),
            "Prony common denominator")
    work = number(row["work_over_pi"])
    require(work*d == amplitude**2*viscous, "cycle work")
    return s, l, work


def check_spectrum(table, inputs):
    fields(table, "equilibrium branches amplitude rows")
    material(table, inputs)
    a, branches, amplitude = inputs
    require(branches and all(g > 0 for g, _ in branches), "expected positive weights")
    previous = None
    for row, w in zip(items(table["rows"], len(FREQUENCIES)), FREQUENCIES):
        has_inverse = (w != 0 or a != 0)
        fields(row, "omega modulus work_over_pi" +
               (" compliance tangent product" if has_inverse else ""))
        s, l, work = check_sum(row, a, branches, amplitude, w)
        require(previous is None or s > previous, "Prony storage must increase")
        previous = s
        require(l >= 0 and work >= 0 and (l > 0) == (w > 0), "passivity")
        if not has_inverse:
            require(s == l == 0, "singular origin")
            continue
        u, v = pair(row["compliance"])
        require(s*u + l*v == 1 and l*u == s*v, "complex inversion")
        tangent, product = number(row["tangent"]), number(row["product"])
        require(s > 0 and u > 0 and tangent*s == l and tangent*u == v, "phase angle")
        require(s*u == product and product*(1+tangent*tangent) == 1, "in-phase product")
        require((product < 1) == (l != 0), "strict product inequality")


def check_signed(table):
    fields(table, "equilibrium branches amplitude omega modulus work_over_pi")
    a, terms, w, amplitude = SIGNED
    material(table, (a, terms, amplitude))
    s, l, work = check_sum(table, a, terms, amplitude, w)
    require(any(g < 0 for g, _ in terms) and s > 0 and l < 0 and work < 0,
            "signed-weight obstruction")


def verify(tables):
    fields(tables, "solids.json spectra.json signed.json binary32.json")
    for row, inputs in zip(items(tables["solids.json"], len(SOLIDS)), SOLIDS):
        check_solid(row, inputs)
    for row, inputs in zip(items(tables["spectra.json"], len(SPECTRA)), SPECTRA):
        check_spectrum(row, inputs)
    check_signed(tables["signed.json"])
    binary32.verify(tables["binary32.json"])


def read_tables():
    return {p.name: read(p.name) for p in (ROOT / "certificates").iterdir()}


if __name__ == "__main__":
    theorems, identities = prove()
    verify(read_tables())
    print(f"Verified {theorems} theorems ({identities} polynomial checks) "
          "and 2 counterexamples (signed weight, binary32)")
