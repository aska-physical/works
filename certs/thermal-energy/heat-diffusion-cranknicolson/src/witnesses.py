"""Print exact modal factors, a stiff implicit solve and four counterexamples."""

from fractions import Fraction
from pathlib import Path
import sys

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
import fixed
import heat


def main():
    print("method  r     G(0) G(pi/2) G(pi)")
    for method, r in (("ftcs", Fraction(1, 2)), ("ftcs", Fraction(3, 5)),
                      ("be", 100), ("cn", 2), ("cn", 100)):
        gains = [heat.certify_mode(method, r, s) for s in (0, Fraction(1, 2), 1)]
        print(f"{method:6}  {str(r):5}", *gains)

    u = heat.step("be", (1, 0), 2, 1, "neumann", 100)
    print("BE r=100 temperatures", *u, "mass", sum(u))
    history = heat.cfl_witness()
    for n in (1, 12):
        v = history[n]
        print(f"FTCS r=3/5 step={n} min={min(v)} max={max(v)}")
    _, cn = heat.cn_witness()
    print("CN r=2 temperatures", *cn, "energy", heat.energy(cn))
    before, after = heat.leak_witness()
    print("broken left ghost, mass change", sum(after) - sum(before))
    drift, residual = fixed.drift_witness()
    if drift == 0 or residual != 0:
        raise ArithmeticError("expected binary32 mass drift and zero integer residual")
    print(f"step=4096 mass change binary32={drift} integer={residual}")


if __name__ == "__main__":
    main()
