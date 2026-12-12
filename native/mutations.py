"""Compile one isolated arithmetic defect at a time into each translation."""

from pathlib import Path
import sys


DEFECTS = (
    ("lever", "alpha = SUB(b, x)", "alpha = SUB(b, a)"),
    ("upper_limit", "LT(b, x)", "LT(b, e)"),
    ("primary_side", "rich = LT(e, x)", "rich = LT(x, e)"),
    ("products", "MUL(eutectic, SUB(e, a))", "MUL(eutectic, SUB(b, e))"),
    ("partition", "MUL(k, r)", "ADD(k, r)"),
    ("liquid_excess", "MUL(remaining, d)", "MUL(r, d)"),
    ("softening", "MUL(VALUE(30000), p)", "MUL(VALUE(300), p)"),
    ("shear", "MUL(VALUE(6), classical)", "MUL(VALUE(5), classical)"),
)


def emit(target):
    original = Path(__file__).with_name("kernel.inc").read_text(encoding="ascii")
    with target.open("w", encoding="ascii") as output:
        for name, old, new in DEFECTS:
            if original.count(old) != 1 or old == new:
                raise ValueError(f"invalid mutation site for {name}")
            altered = original.replace(old, new).replace("NAME(run)", f"NAME({name})")
            output.write(altered + "\n")
        output.write("const struct mutation NAME(mutations)[] = {\n")
        for name, _, _ in DEFECTS:
            output.write('    {"%s", NAME(%s)},\n' % (name, name))
        output.write("    {NULL, NULL}\n};\n")


if __name__ == "__main__":
    emit(Path(sys.argv[1]))
