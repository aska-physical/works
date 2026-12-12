"""Emit one independently compiled arithmetic fault per output column."""

from pathlib import Path


FAULTS = {
    "QC": ("sub(peltier, joule)", "add(peltier, joule)"),
    "WORK": ("twice(add(mul(mul(s, dt), i), joule))", "twice(joule)"),
    "BEST_COP_N": ("mul(p, tc)", "mul(p, th)"),
    "BEST_COP_D": ("mul(dt, add(p, q))", "mul(dt, sub(p, q))"),
    "POWER_N": ("square(mul(s, dt))", "mul(s, dt)"),
    "POWER_D": ("broadcast(400)", "broadcast(200)"),
    "MATCHED_ETA_N": ("twice(mul(ss, dt))", "mul(ss, dt)"),
    "MATCHED_ETA_D": ("broadcast(8)", "broadcast(4)"),
    "BEST_ETA_N": ("mul(dt, sub(p, q))", "mul(dt, add(p, q))"),
    "BEST_ETA_D": ("mul(q, tc)", "mul(q, th)"),
    "SQUARE_GAP": ("add(th, tc)", "twice(th)"),
    "KR_N": ("mul(square(b), y)", "mul(square(b), x)"),
    "KR_D": ("WRITE(KR_D, xy)", "WRITE(KR_D, square(x))"),
    "OPTIMUM": ("mul(c, d)", "mul(c, c)"),
    "EXCESS": ("sub(kr, mul(xy, optimum))", "add(kr, mul(xy, optimum))"),
}


def generate():
    source = Path(__file__).with_name("equations.inc").read_text(encoding="utf-8")
    print("#define JOIN_RAW(a, b) a ## b")
    print("#define JOIN(a, b) JOIN_RAW(a, b)")
    for column, (old, new) in FAULTS.items():
        if source.count(old) != 1 or old == new:
            raise ValueError(f"invalid mutation site for {column}")
        name = f"JOIN(FUNCTION, _fault_{column})"
        print("static " + source.replace(old, new).replace("FUNCTION", name))
    print("const mutation JOIN(FUNCTION, _mutants)[] = {")
    for column in FAULTS:
        print(f'    {{"{column}", JOIN(FUNCTION, _fault_{column}), {column}}},')
    print("    {NULL, NULL, 0}\n};")


if __name__ == "__main__":
    generate()
