"""Verify the evidence without calling a generator or trusting a file digest."""

from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cancellation
import columns
from identities import vessel_proofs
from vessels import DESIGNS


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "duplicate field")
    return obj


def reject(token):
    raise ValueError(f"invalid number {token}")


def parse(text):
    return json.loads(text, object_pairs_hook=unique, parse_float=reject, parse_constant=reject)


def verify_vessels(records):
    require(type(records) is list and len(records) == len(DESIGNS), "vessel count")
    for design, record in zip(DESIGNS, records):
        a, b, p, q, y = map(Q, design)
        require(0 < a < b and p > 0 and q >= 0 and y > 0, "vessel domain")
        require(type(record) is dict and record.get("inputs") == list(map(str, design)),
                "vessel inputs")
        wall = record.get("wall")
        require(type(wall) is list and len(wall) == 3, "wall samples")
        d = (b-a)*(b+a)
        # Interpolate radial traction linearly in 1/r² between both boundaries.
        # The axial stress follows from force balance on one end cap.
        axial = (p*a*a - q*b*b)/d
        for r, row in zip((a, (a+b)/2, b), wall):
            w = (1/r**2 - 1/b**2)/(1/a**2 - 1/b**2)
            radial = -p*w - q*(1-w)
            hoop = 2*axial - radial
            offset = hoop - axial
            tresca, mises = 2*abs(offset), 3*offset**2
            require(row == dict(radius=str(r), radial=str(radial), hoop=str(hoop),
                                axial=str(axial), tresca=str(tresca),
                                mises_squared=str(mises),
                                margins=[str(y-tresca), str(y*y-mises)]),
                    "stress or first-yield margin")
        expected = {"wall": wall, "inputs": list(map(str, design))}
        if not q:
            k = b/a
            peak = p*(1+k*k)/(k*k-1)
            require(Q(wall[0]["hoop"]) == peak, "bore peak")
            expected.update(thin=str(p/(k-1)), hoop_gap=str(p*k/(k+1)),
                            tresca_gap=str(p*(2*k+1)/(k+1)),
                            tresca_excess=str(2*p/(k*k-1)),
                            mises_squared_excess=str(3*p**2*(2*k*k-1)/(k*k-1)**2))
        require(record == expected, "vessel fields or obstruction witness")


def counterexamples(data):
    # Each condition below falsifies the named proposition for a fixed,
    # independently checked witness. Report only after checking all domains.
    v, c, f = data["vessels"], data["columns"], data["binary32"]
    trial, gap, reverse = v[0], v[1], v[5]
    inner = trial["wall"][0]
    pinned = c["designs"][2]
    eccentric = c["exact_secant"]
    return {
        "A thin-wall pass ensures a positive bore Tresca margin":
            Q(trial["thin"]) < Q(trial["inputs"][-1]) and Q(inner["margins"][0]) < 0,
        "The hoop correction is internal pressure times a/(a+b)":
            gap["inputs"][:4] == ["1", "2", "3", "0"] and Q(gap["hoop_gap"]) == 2 != Q(3, 1+2),
        "Hoop stress always peaks at the bore, even under greater external pressure":
            Q(reverse["wall"][0]["hoop"]) < Q(reverse["wall"][-1]["hoop"]),
        "Euler stress is attainable for a short elastic column":
            pinned["end"] == "pinned-pinned" and Q(pinned["stress"][0]) > 4*Q(c["material"]["yield"]),
        "Concentric first-yield capacity survives eccentric loading":
            Q(eccentric["capacity"])*2 == Q(c["material"]["yield"]) < Q(eccentric["euler"]),
        "Binary32 subtraction of squares is as accurate as the factored product":
            f["naive"] != f["exact"] == f["factored"],
    }


def verify(data):
    require(type(data) is dict and set(data) == {"vessels", "columns", "binary32"},
            "certificate fields")
    verify_vessels(data["vessels"])
    theorems = list(vessel_proofs())
    columns.verify(data["columns"])
    theorems.extend((
        "Strict rational enclosure of pi squared",
        "Four end conditions and sixteenfold Euler load separation",
        "Squared critical slenderness and short-column yield obstruction",
        "First-yield capacity loss under equal end eccentricities",
    ))
    cancellation.verify(data["binary32"])
    claims = counterexamples(data)
    for claim, refuted in claims.items():
        require(refuted, f"missing counterexample to {claim}")
    return theorems, claims


def main():
    if len(sys.argv) > 2:
        raise SystemExit("expected at most one certificate path")
    path = Path(sys.argv[1]) if len(sys.argv) == 2 else HERE.parent/"certs"/"structure.json"
    theorems, claims = verify(parse(path.read_text(encoding="utf-8")))
    print(f"{len(theorems)} theorems verified")
    for result in theorems:
        print(f"  {result}")
    print(f"{len(claims)} counterexamples verified against the following claims")
    for claim in claims:
        print(f"  {claim}")


if __name__ == "__main__":
    main()
