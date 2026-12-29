"""Challenge the semantic verifier, with regeneration and digest checks bypassed."""

from copy import deepcopy
import json
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parent
VERIFIER = runpy.run_path(str(ROOT / "verify.py"))
GENERATOR = runpy.run_path(str(ROOT / "generate.py"))

# Each replacement must build successfully, change the example and be
# rejected by the unmodified mathematical checks.
CHANGES = (
    ("means", "tail = 2 * power", "tail = power"),
    ("means", "2 * power / (2*j + 1)", "2 * power / (2*j + 2)"),
    ("means", "return -high, -low", "return -low, -high"),
    ("means", "return k*a + lo, k*b + hi", "return k*a + lo, k*a + hi"),
    ("means", "lower = upper = a", "lower = upper = a/2"),
    ("means", "L_lo=lower", "L_lo=upper"),
    ("means", "Q_hi=ua*upper", "Q_hi=ua*lower"),
    ("means", "ua*(a+b)/2", "ua*(a+b)/3"),
    ("designs", "n/(1+n)", "n/(2+n)"),
    ("designs", "(1-factor)/(1-r*factor)", "(1-factor)/(1+r*factor)"),
    ("designs", "(1-factor)/(1+r)", "(1-factor)/(2+r)"),
    ("designs", "scale = 1-r", "scale = 1+r"),
    ("designs", "100*min(ch, cc)*eps", "100*max(ch, cc)*eps"),
    ("designs", "h - q/ch", "h - q/cc"),
    ("designs", "c + q/cc", "c + q/ch"),
    ("designs", "outlet_gap=ho-co", "outlet_gap=co-ho"),
    ("designs", "S_lo=ch*hot[0]", "S_lo=ch*hot[1]"),
    ("violations", "(h-co, ho-c)", "(h-c, ho-co)"),
    ("violations", "signed_L_lo=-bounds", "signed_L_lo=bounds"),
    ("fouling", "g/(1+g*rf)", "g/(1+rf)"),
    ("fouling", "N_f=f/c", "N_f=g/c"),
    ("fouling", "dirty = g/(g+c), f/(f+c)", "dirty = g/(g+c), f/(g+c)"),
    ("fouling", "100*c*(clean-dirty)", "100*c*(dirty-clean)"),
    ("fouling", "specific_factor=1+g*rf", "specific_factor=1+rf"),
    ("fouling", "1/(1-g*rf)", "1/(1+g*rf)"),
    ("fouling", 'else "infeasible"', "else F(1)"),
    ("losses", "F(p, q)-1", "F(q, p)-1"),
    ("losses", "s**(k*(m-n))", "s**(k*(m+n))"),
    ("losses", "pf_loss=pf-pf_f", "pf_loss=cf-cf_f"),
    ("dominance", "[1, 2, 0, 1]", "[1, 2, 0, -1]"),
    ("dominance", "[1, 1, -2]", "[1, 1, 2]"),
    ("dominance", "s ** (m + n)", "s ** (m - n)"),
    ("dominance", "lower / (1 + lower)", "lower / (2 + lower)"),
)


def expect_failure(check, data, label):
    try:
        check(data)
    except ValueError:
        return
    raise RuntimeError(f"mutation survived: {label}")


def formulas(original):
    with TemporaryDirectory() as directory:
        path = Path(directory) / "variant.py"
        for table, old, new in CHANGES:
            source = "dominance.py" if table == "dominance" else "generate.py"
            text = (ROOT / source).read_text(encoding="utf-8")
            if text.count(old) != 1:
                raise RuntimeError(f"ambiguous mutation: {old}")
            path.write_text(text.replace(old, new), encoding="utf-8")
            variant = runpy.run_path(str(path))
            if table == "dominance":
                changed = variant["build"]()
            else:
                rows = list(variant[table]())
                changed = json.loads(json.dumps(rows, default=GENERATOR["rational"]))
            if changed == original[table]:
                raise RuntimeError(f"ineffective mutation: {old}")
            expect_failure(VERIFIER["check_tables"], {**original, table: changed}, old)


def corrupt(record, key):
    value = record[key]
    if value.startswith("0x"):
        return f"0x{int(value, 16) ^ 1:08x}"
    if value == "NaN":
        return "0"
    return str(VERIFIER["rational"](value) + 1)


def main():
    data = VERIFIER["load"]()
    VERIFIER["check_tables"](data)
    formulas(data)
    witness = data["rounding"]
    for key in witness:
        changed = deepcopy(witness)
        changed[key] = corrupt(changed, key)
        expect_failure(VERIFIER["ROUNDING"]["verify"], changed, key)
    count = len(CHANGES) + len(witness)
    print(f"Python mutations killed: {count}/{count} (100%) "
          f"including {len(CHANGES)} source changes and {len(witness)} rounding faults")


if __name__ == "__main__":
    main()
