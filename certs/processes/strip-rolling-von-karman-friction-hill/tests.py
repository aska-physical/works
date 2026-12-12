"""Negative fixtures and single-edit mutation tests. No native imports."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import ast
import json


def require(ok, reason):
    if not ok:
        raise RuntimeError(reason)


def rejected(function, *args):
    try:
        function(*args)
    except ValueError:
        return
    raise RuntimeError(f"unexpected acceptance in {function.__name__}")


def change_leaves(tree, path=()):
    if type(tree) in (dict, list):
        items = tree.items() if type(tree) is dict else enumerate(tree)
        for key, value in items:
            for new, where in change_leaves(value, path+(key,)):
                other = tree.copy()
                other[key] = new
                yield other, where
    elif type(tree) is bool:
        yield not tree, path
    elif type(tree) is int:
        yield tree+1, path
    elif "bits" in path:
        yield f"{int(tree, 16) ^ 1:08x}", path
    else:
        yield str(Q(tree)+1), path


def check_certificates(verify):
    count = 0
    for file in sorted(Path("certificates").glob("*.json")):
        original = json.loads(file.read_bytes())
        verify["validate"](file.stem, original)
        for changed, where in change_leaves(original):
            # Bypass the manifest entirely. Each law has to reject the edit.
            try:
                verify["validate"](file.stem, changed)
            except ValueError:
                count += 1
            else:
                raise RuntimeError(f"surviving certificate edit at {file.stem} {where}")
    require(count > 0, "empty mutation set")
    print(f"Certificate leaves killed {count}/{count}")


def bad_inputs(oracle, verify, batch):
    bad = [
        (oracle["bite"], 0, 1, Q(1, 2)), (oracle["bite"], 5, 10, 1),
        (oracle["bite"], 5, 0, 1), (oracle["bite"], 5, 2, -1),
        (oracle["bite"], True, 1, 1), (oracle["gauge"], 0),
        (oracle["normal32"], 0), (oracle["normal32"], 1 << 128),
        (oracle["normal32"], Q(1, 1 << 127)),
    ]
    args = [85, 17, [Q(2, 9), Q(1, 13), 0], [Q(4, 5)]*2, 1, 1, 1, Q(1, 128)]
    require(oracle["slab"](*args)["force"] == 90, "control pass")
    for j, val in ((0, 0), (1, -1), (2, [Q(2, 9), 0, 0]), (2, [Q(2, 9), 0]),
                   (3, [0, 1]), (3, [Q(1, 10)]*2), (3, [2, 2]),
                   (3, [Q(4, 5), Q(4, 7)]), (4, 0), (5, 0), (6, 0), (7, 0)):
        copy = args.copy()
        copy[j] = val
        bad.append((oracle["slab"], *copy))
    for text in ("0/0", "00", "1/2/3", "+1", "1e9999999999", "2/4", "-0", True, 1):
        bad.append((verify["number"], text))
    key = "binary32"
    raw = Path("certificates/binary32.json").read_bytes()
    for data in (raw[:-1], b"{}", raw + b" ", b"null\n", raw.replace(
            b'"draft": 316,', b'"draft": 316, "draft": 316,'), raw.replace(
            b'"draft": 316,', b'"draft": 316.0,'), raw.replace(b'"radius"', b'"extra"')):
        bad.append((verify["parse"], key, data))
    row = next(batch["rows"](1))
    for value in (row[:-1], row+(1,), (True,)+row[1:], (-1,)+row[1:]):
        bad.append((batch["mask"], value))
    for j in range(24):
        altered = list(row)
        altered[j] = (1 << 32)-1
        bad.append((batch["mask"], altered))
    for fn, *params in bad:
        rejected(fn, *params)
    print(f"Invalid inputs rejected {len(bad)}/{len(bad)}")


CONSTRUCTION = (
    ("small = radius * mu**2", "small = radius * mu"),
    ("self_entry=margin >= 0", "self_entry=margin > 0"),
    ("- draft * (4 * radius - draft)", "- draft * (4 * radius + draft)"),
    ("lo = Fraction(j, scale)", "lo = Fraction(j - 1, scale)"),
    ("flux = h[n] * speed", "flux = h[0] * speed"),
    ("forward_slip=(velocities[-1] - speed) / speed",
     "forward_slip=(velocities[-1] - speed) / velocities[-1]"),
    ("backward_slip=(speed - velocities[0])", "backward_slip=(speed + velocities[0])"),
    ("neutral_shear=Fraction(0)", "neutral_shear=Fraction(1)"),
    ("mean - drag", "mean + drag"),
    ("if i < n else -1", "if i < n else 1"),
    ("length / (h[0] + h[-1])", "length / (2*h[0])"),
    ("width * average * dx", "width * p[i] * dx"),
    ("moment += width * radius", "moment += 2 * width * radius"),
    ("loss = 2 * width", "loss = width"),
    ("work = width * flux", "work = 2 * width * flux"),
    ("power = 2 * moment", "power = moment"),
    ("compliance * force / (width * d)", "compliance * force / (width + d)"),
    ("total <= critical", "total < critical"),
    ("threshold=(critical - d)", "threshold=(critical + d)"),
    ("d * (r - d/4)) /", "d * (r + d/4)) /"),
    ("twice > scaled.denominator", "twice < scaled.denominator"),
    ("exact -= mu.denominator", "exact += mu.denominator"),
)
VERIFICATION = (
    ("t <= m*m", "t < m*m"),
    ("v[0] < vr == v[n]", "v[0] < vr < v[n]"),
    ("4*tau*dx", "2*tau*dx"),
    ("2*T*omega", "T*omega"),
    ("h <= limit),", "h < limit),"),
    ("Q(1, 1 << 24)", "Q(1, 1 << 23)"),
)
PREDICATES = (
    ("tangent2 <= mu * mu", "tangent2 < mu * mu"),
    ("h0 * v0 == hn * vn", "h0 * v0 == h1 * vn"),
    ("2 * tau * (L - b)", "2 * tau * b"),
    ("force == lower *", "force < lower *"),
    ("h0 + h1 <= gauge", "h0 + h1 < gauge"),
    ("(V - q / H0)", "(V + q / H0)"),
    ("drive >= resistance and", "drive < resistance and"),
)
PROBE_MASKS = (0x1EFFFA9, 0x1EDFFE9, 0x16D3F98, 0x57D7FAD, 0x661F82, 0x1EFFFE9)


def mutations(file, changes, work):
    source = Path(file).read_text(encoding="utf-8")
    for old, new in changes:
        require(source.count(old) == 1 and old != new, "ambiguous edit " + old)
        work.write_text(source.replace(old, new), encoding="utf-8")
        yield old, run_path(str(work))


def verify_claims(builder, checker):
    for name, claim in builder["certificates"]().items():
        checker["parse"](name, builder["encode"](claim))


def check_sources(oracle, verify, batch):
    verify_claims(oracle, verify)
    probes = list(batch["rows"](len(PROBE_MASKS)))
    require(tuple(map(batch["mask"], probes)) == PROBE_MASKS, "probe mismatch")
    with TemporaryDirectory() as temp:
        path = Path(temp) / "altered.py"
        for _, altered in mutations("oracle.py", CONSTRUCTION, path):
            rejected(verify_claims, altered, verify)
        for _, altered in mutations("verify.py", VERIFICATION, path):
            rejected(verify_claims, oracle, altered)
        for name, altered in mutations("batch.py", PREDICATES, path):
            require(tuple(map(altered["mask"], probes)) != PROBE_MASKS, "surviving " + name)
    n = len(CONSTRUCTION) + len(VERIFICATION) + len(PREDICATES)
    print(f"Source mutations killed {n}/{n}")


def main():
    for file in [*Path(".").glob("*.py"), *Path("native").glob("*.py")]:
        tree = ast.parse(file.read_bytes())
        require(not any(isinstance(x, ast.Assert) for x in ast.walk(tree)), str(file))
    oracle, verify, batch = map(run_path, ("oracle.py", "verify.py", "batch.py"))
    # Check exact half-way cases, including a carry into the next binade.
    for e in (-30, 0, 20):
        for j in (0, 1, 2, (1 << 23)-1):
            lower = (1 << 23) + j
            unit = Q(2)**(e-23)
            tie = (lower+Q(1, 2))*unit
            even = (lower+j%2)*unit
            require(oracle["normal32"](tie)[0] == batch["single"](tie) == even, "tie")
    bad_inputs(oracle, verify, batch)
    check_certificates(verify)
    check_sources(oracle, verify, batch)


if __name__ == "__main__":
    main()
