"""Emit a separate function for each single source substitution."""

from pathlib import Path


CHANGES = (
    ("balanced numerator", "ua, MUL(hi,", "lo, MUL(hi,"),
    ("balanced denominator", "ADD(ua, lo)", "ADD(ua, one)"),
    ("counter numerator", "SUB(scale, x)", "SUB(scale, e)"),
    ("counter denominator", "MUL(x, lo)", "MUL(x, hi)"),
    ("parallel numerator", "SUB(scale, e)", "SUB(SUB(scale, one), e)"),
    ("parallel denominator", "ADD(hi, lo)", "ADD(hi, hi)"),
    ("fouling resistance", "MUL(ua, READ(RESISTANCE))", "READ(RESISTANCE)"),
    ("clean conductance", "MUL(unit, ua)", "MUL(unit, lo)"),
    ("capacity for NTU", "MUL(den, lo)", "MUL(den, hi)"),
    ("hot duty", "MUL(ch, SUB(h0, h1))", "MUL(cc, SUB(h0, h1))"),
    ("cold duty", "SUB(c1, c0)", "SUB(c0, c1)"),
    ("inlet pairing", "one), c0, c1", "one), c1, c0"),
    ("outlet pairing", "one), c1, c0", "one), c0, c1"),
    ("limiting end", "MIN(d0, d1)", "MAX(d0, d1)"),
    ("gap equality", "GT(READ(REQUIRED_GAP), gap), zero, one",
     "GT(gap, READ(REQUIRED_GAP)), one, zero"),
    ("inlet entropy", "MUL(qh, d0)", "MUL(qh, d1)"),
    ("outlet entropy", "MUL(qh, d1)", "MUL(qh, d0)"),
    ("energy balance", "EQ(qh, qc)", "GT(qh, qc)"),
    ("zero approach", "MIN(qh, gap)", "MIN(qh, ADD(gap, one))"),
)


def main():
    body = Path(__file__).with_name("evaluate.inc").read_text(encoding="utf-8")
    for i, (_, old, new) in enumerate(CHANGES):
        if body.count(old) != 1:
            raise ValueError(f"ambiguous mutation: {old}")
        print(f"#if WIDTH == 1\n#define scalar_tail mutant_tail_{i}\n#endif")
        variant = body.replace(old, new).replace("void FUNCTION", f"static void mutant_{i}")
        print(variant.replace("void scalar_tail", "static void scalar_tail"))
        print("#undef scalar_tail")
    print("const struct mutation MUTANTS[] = {")
    for i, (label, _, _) in enumerate(CHANGES):
        print(f'    {{"{label}", mutant_{i}}},')
    print("    {NULL, NULL}\n};")


if __name__ == "__main__":
    main()
