"""Change one source expression at a time. Only a mathematical rejection counts."""

import json
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parent
VERIFY = runpy.run_path(str(ROOT / "verify.py"))
ROUNDING = runpy.run_path(str(ROOT / "rounding.py"))

# Each replacement must run to completion and reach the indicated check.
FAULTS = {
    "modules": (
        ("peak = s*t / r", "peak = s*h / r", "peak and span"),
        ("z*t*t / 2", "z*t*t", "peak and span"),
        ("k*(limit-d)", "k*(limit+d)", "cooling limit"),
        ("peak*(1+u)", "peak*(1-u)", "zero-cooling roots"),
        ("s*d / (r*(m-1))", "s*d / (r*(m+1))", "COP current"),
        ("(m*t-h)/(d*(m+1))", "(m*t-h)/(d*m)", "COP ceiling"),
        ("s*t*i - r*i*i/2", "s*t*i + r*i*i/2", "cold heat"),
        ("r*i*i/2 - k*d", "r*i*i/2 + k*d", "cold heat"),
        ("i * (s*d + r*i)", "i * (s*d + 2*r*i)", "hot heat"),
        ("COP=qc/work", "COP=qc/(2*work)", "COP gap"),
        ("ZT=m*m-1", "ZT=z*t", "figure of merit"),
        ("m=m,", "m=m*m,", "positive square root"),
        ("(s*d)**2/(4*r)", "(s*d)**2/(2*r)", "maximum power"),
        ("Carnot=d/h", "Carnot=d/t", "Carnot ceiling"),
        ("d*(m-1)/(m*h+t)", "d*(m-1)/(m*h+h)", "maximum efficiency"),
        ("r*(1+load)", "r*(2+load)", "generator current"),
        ("power = i*i*r*load", "power = i*i*r", "generator heat flow"),
        ("eta=power/heat", "eta=2*power/heat", "thermal efficiency"),
    ),
    "couples": (
        ("a*kn / (b*kp)", "a*kp / (b*kn)", "aspect ratio"),
        ("rp/p + rn/n", "rp/n + rn/p", "series and parallel composition"),
        ("(a+b)**2", "a*a+b*b", "positive KR root"),
        ("Z=(sp-sn)", "Z=(sp+sn)", "couple figure of merit"),
    ),
    "metals": (
        ("lorenz*sigma*t", "lorenz*sigma", "small thermopower hypothesis"),
        ("1+lattice/electronic", "1-lattice/electronic", "metal figure of merit"),
    ),
}


def formula_mutants():
    source = (ROOT / "generate.py").read_text(encoding="utf-8")
    with TemporaryDirectory() as directory:
        path = Path(directory) / "mutant.py"
        for table, faults in FAULTS.items():
            check = VERIFY["check_" + table[:-1]]
            clean = VERIFY["read"](table)
            for row in clean:
                check(row)
            for old, new, expected in faults:
                if old == new or source.count(old) != 1:
                    raise RuntimeError(f"ambiguous mutation site {old}")
                path.write_text(source.replace(old, new), encoding="utf-8")
                mutant = runpy.run_path(str(path))
                rows = json.loads(mutant["encode"](list(mutant[table]())))
                if rows == clean or len(rows) != len(clean):
                    raise RuntimeError(f"invalid mutant {new}")
                try:
                    for row in rows:
                        check(row)
                except ValueError as error:
                    if str(error) != expected:
                        raise
                    yield old
                else:
                    raise RuntimeError(f"surviving formula {new}")


def rounding_mutants():
    original = VERIFY["read"]("binary32")
    check = VERIFY["verify_witness"]
    check(original)
    for label, changed in ROUNDING["mutations"](original):
        try:
            check(changed)
        except ValueError:
            yield label
        else:
            raise RuntimeError(f"surviving record {label}")


if __name__ == "__main__":
    formulae = len(set(formula_mutants()))
    records = len(set(rounding_mutants()))
    if (formulae, records) != (24, 8):
        raise RuntimeError("incomplete mutation suite")
    print(f"Python mutations killed: {formulae}/24 formulae, {records}/8 rounding records (100%)")
