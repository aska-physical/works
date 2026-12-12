"""Construct the certificates or compare a fresh rendering with the release."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import binary32
import cases as c


def exact(value):
    if type(value) not in (int, Q):
        raise TypeError("expected an integer or fraction")
    return Q(value)


def invariant(d):
    return dict(name=d.name, temperature_C=d.temperature, components=2, phases=d.phases,
                constituent=d.constituent, wt_percent=[d.a, d.e, d.b],
                freedom=2 - len(d.phases) + 1)


def lever(a, x, b):
    a, x, b = map(exact, (a, x, b))
    if a >= b:
        raise ValueError("tie line must have positive width")
    return (b - x) / (b - a), (x - a) / (b - a)


def partition(d, x):
    x = exact(x)
    u, v = lever(d.a, x, d.b)
    if x < d.a or x > d.b:
        return dict(name=d.name, kind="counterexample", low=u, high=v, bulk=x,
                    single_phase=d.phases[0 if x < d.a else 2])
    if x <= d.e:
        primary, reacted = lever(d.a, x, d.e)
        phase = d.phases[0] if primary else "none"
    else:
        reacted, primary = lever(d.e, x, d.b)
        phase = d.phases[2]
    left, right = lever(d.a, d.e, d.b)
    return dict(name=d.name, bulk=x, low=u, high=v, primary=primary, phase=phase,
                reacted=reacted, reacted_low=reacted * left, reacted_high=reacted * right)


def freeze(d, x, limit):
    """Freeze an increment at the initial interfacial concentration."""
    x, limit = exact(x), exact(limit)
    k = exact(d.a) / exact(d.e)
    if d.phases[1] != "liquid" or not (0 < k < 1 and d.a <= x < d.e and 0 < limit < 1):
        raise ValueError("outside the hypoeutectic path")
    liquid, cl = Q(1), x
    trace = []
    while cl < d.e:
        cs = k * cl
        r = min(limit, (d.e - cl) / (d.e - cs))
        frozen = liquid * r
        liquid -= frozen
        cl = (cl - r * cs) / (1 - r)
        trace.append(dict(r=r, frozen=frozen, solid_concentration=cs, liquid=liquid,
                          liquid_concentration=cl))
    equilibrium = lever(d.a, x, d.e)[1]
    return dict(name=d.name, bulk=x, limit=limit, k=k, steps=trace,
                equilibrium=equilibrium, remaining=liquid, excess=liquid - equilibrium)


def strength(t):
    t = exact(t)
    if t <= 0:
        raise ValueError("a grain root must be positive")
    classical = c.BASE + c.SLOPE / t
    actual = min(classical, c.BASE + c.SLOPE * t / c.CRITICAL_ROOT**2)
    wall = 6 * classical > c.MODULUS
    return dict(root=t, diameter=t*t, classical=classical, strength=actual,
                regime="sliding" if t < c.CRITICAL_ROOT else "Hall–Petch",
                kind="counterexample" if wall else "instance")


def hold(time):
    time = exact(time)
    if time < 0:
        raise ValueError("negative hold time")
    # Only bounds are known between the supplied start and finish times.
    return dict(temperature_C=c.HOLD_TEMP, bulk=c.STEEL.e, seconds=time,
                start_s=c.START, finish_s=c.FINISH,
                pearlite_min=int(time >= c.FINISH), pearlite_max=int(time > c.START))


def tables():
    return {
        "invariants": [invariant(d) for d in c.DIAGRAMS],
        "partitions": [partition(d, x) for d in c.DIAGRAMS for x in d.charges()],
        "outside": [partition(d, x) for d in c.DIAGRAMS for x in d.outside],
        "solidification": [freeze(*path) for path in c.PATHS],
        "strength": [strength(t) for t in c.ROOTS],
        "holds": [hold(t) for t in c.TIMES],
        "binary32": binary32.generate(),
    }


def render():
    data = {f"data/{name}.jsonl": c.serialise(rows) for name, rows in tables().items()}
    data["SHA256SUMS"] = "".join(f"{sha256(data[path]).hexdigest()}  {path}\n"
                               for path in sorted(data)).encode("ascii")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace tables and manifest")
    args = parser.parse_args()
    if args.write:
        (c.ROOT / "data").mkdir(exist_ok=True)
    data = render()
    names = {f"data/{p.name}" for p in (c.ROOT / "data").glob("*.jsonl")}
    if names - data.keys():
        raise SystemExit("unexpected certificate table")
    for path, content in data.items():
        target = c.ROOT / path
        if args.write:
            target.write_bytes(content)
        elif target.read_bytes() != content:
            raise SystemExit(f"regeneration mismatch in {path}")
    print("wrote certificates" if args.write else "regeneration and manifest match byte for byte")


if __name__ == "__main__":
    main()
