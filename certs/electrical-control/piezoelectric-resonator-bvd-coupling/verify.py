"""Independent circuit replay, coefficient checking and strict parsing."""

import json
from fractions import Fraction as F
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from examples import DESIGNS, MATERIALS
import laws
import quartz


def require(condition, where):
    if not condition:
        raise ValueError("verification failed at " + where)


def equal(actual, expected, where):
    # In particular, true and 1 must never be interchangeable.
    require(type(actual) is type(expected), where)
    if isinstance(expected, dict):
        require(actual.keys() == expected.keys(), where)
        for key, entry in expected.items():
            equal(actual[key], entry, f"{where}/{key}")
    elif isinstance(expected, list):
        require(len(actual) == len(expected), where)
        for index, entry in enumerate(expected):
            equal(actual[index], entry, f"{where}/{index}")
    else:
        require(actual == expected, where)


def reject(token):
    raise ValueError("invalid numeric literal " + token)


def unique(pairs):
    fields = dict(pairs)
    require(len(fields) == len(pairs), "duplicate JSON key")
    return fields


def read(path):
    return json.loads(path.read_bytes(), parse_float=reject, parse_constant=reject,
                      object_pairs_hook=unique)


def inverse(real, scaled_imag, s):
    """Reciprocal in the basis (1, j omega) with omega^2 = s."""
    norm = real**2 + s * scaled_imag**2
    return real / norm, -scaled_imag / norm


def parallel(L, c, p, r, s):
    """Combine a series arm and shunt directly, with no cleared polynomials."""
    arm = L - 1 / (s * c)
    if r == arm == 0:
        return {"Y": None, "Z": ["0", "0"], "inductive": False}
    g, b = inverse(r, arm, s)
    b += p
    y = [str(g), str(b)]
    if g == b == 0:
        return {"Y": y, "Z": None, "inductive": False}
    real, imag = inverse(g, b, s)
    require(real >= 0, "passivity")
    return {"Y": y, "Z": [str(real), str(s * imag)], "inductive": imag > 0}


def design(name, *parameters):
    L, c, p, r, load = map(F, parameters)
    S = 1 / (L * c)
    P = S + 1 / (L * p)
    merit2 = 1 / (S * (p * r)**2)
    q2 = S * (L / r)**2
    k2 = (P - S) / P
    require(0 < k2 < 1 and merit2 == q2 * k2**2 / (1 - k2)**2, "coupling")
    # The polynomial for positive detuning is x^2 - b x + h.
    h = 1 / q2
    b = c / p - h
    peak = S * (1 + b / 2)
    exists = peak > S and parallel(L, c, p, r, peak)["inductive"]
    require(exists == (b > 0 and b**2 > 4 * h), "vertex criterion")
    require(not exists or merit2 > 4, "damping obstruction")

    grid = {S / 2, S, (S + P) / 2, P, 2 * P}
    if exists or name == "tangent":
        grid.add(peak)
    if name == "quartz":
        grid.add(F(60_000_004**2))

    loads, previous = [], P
    for cap in (load / 10, load, 10 * load):
        w = S + 1 / (L * (p + cap))
        require(S < w < previous, "pulling order")
        port = parallel(L, c, p, F(0), w)
        require(F(port["Z"][1]) == 1 / cap, "series cancellation")
        require(P - w < S * c * cap / p**2 and w - S < S * c / cap, "limit bounds")
        loads.append([str(cap), str(w)])
        previous = w
        grid.add(w)

    sweep = []
    for s in sorted(grid):
        ideal = parallel(L, c, p, F(0), s)
        actual = parallel(L, c, p, r, s)
        extra = parallel(L, c, p + load, r, s)
        require(ideal["inductive"] == (S < s < P), "lossless band")
        x = s / S - 1
        require(actual["inductive"] == (x * (c / p - x) > h * (1 + x)), "lossy sign")
        require(not actual["inductive"] or exists, "missing band")
        require(F(extra["Y"][1]) - F(actual["Y"][1]) == load, "static shunt")
        if name == "tangent" and s == peak:
            require(actual["Z"][1] == "0" and not exists, "tangency")
        sweep.append({"omega2": str(s), "lossless": ideal, "lossy": actual,
                      "extra_shunt": extra})
    return {
        "name": name, "Lm_Cm_C0_Rm_CL": list(map(str, parameters)),
        "series2": str(S), "parallel2": str(P), "k_eff2": str(k2),
        "M2": str(merit2), "inductive_witness2": str(peak) if exists else None,
        "CL_and_omegaL2": loads, "sweep": sweep,
    }


def energy(s, e, d):
    s, e, d = map(F, (s, e, d))
    determinant = s * e - d**2
    # Stress = -d, electric field = s is non-zero, even if d is zero.
    test = s * (-d)**2 + 2 * d * (-d) * s + e * s**2
    require(test == s * determinant, "energy direction")
    return {"s_E_epsilon_T_d": list(map(str, (s, e, d))),
            "k2_and_stable": [str(1 - determinant / (s * e)), test > 0]}


def check_counterexamples(records):
    s = F(3, 2)
    q = parallel(F(1), F(1), F(1), F(0), s)["Z"][1]
    require(q == "1" and (s - 1) / (1 - s / 2) == 2, "prefactor")
    k2 = (F(2) - 1) / 2
    resistance = F(1, 3)
    product2 = (k2 / resistance)**2
    scaled = parallel(F(1), F(1), F(1), resistance, s)["Z"][1]
    require(product2 < 4 < 1 / resistance**2 and F(scaled) > 0, "quality convention")
    r = F(4, 9)
    discriminant = 1 - 6 * r**2 + r**4
    require(1 / r > 2 and discriminant < 0, "insufficient merit")
    quartz.verify(records.get("quartz"))
    equal(records, {
        "shunt-only prefactor": {"omega2": str(s), "omega_Im_Z": q, "misnormalised": "2"},
        "motional Q convention": {
            "Rm": str(resistance), "omega2": str(s), "M2": str(1 / resistance**2),
            "omega_Im_Z": scaled, "Qm2_times_k_eff4": str(product2),
        },
        "converse above two": {"Rm": str(r), "M2": str(1 / r**2),
                               "discriminant": str(discriminant), "inductive_witness2": None},
        "quartz": records["quartz"],
    }, "counterexamples")


def verify(directory):
    proofs = read(directory / "laws.json")
    equal(proofs, laws.expand(statements=True), "polynomials")
    equal(proofs, laws.expand(statements=False), "factorisations")
    require(len(proofs) == 12 and sum(map(len, proofs.values())) == 44, "theorem census")
    designs = read(directory / "designs.json")
    equal(designs, [design(*params) for params in DESIGNS], "designs")
    equal(read(directory / "energy.json"), [energy(*terms) for terms in MATERIALS], "energy")
    counters = read(directory / "counterexamples.json")
    check_counterexamples(counters)
    print(f"Verified {len(proofs)} theorems ({sum(map(len, proofs.values()))} identities), "
          f"{len(counters)} counterexamples, {sum(len(d['sweep']) for d in designs)} "
          f"frequency points in three circuits and {len(MATERIALS)} energy cases")


if __name__ == "__main__":
    verify(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "data")
