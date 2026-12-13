"""Construct the finite certificate corpus and verify its mathematical identities."""

import json
import sys
from fractions import Fraction as Q
from itertools import chain
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import drift
from src.exact import add, check, cross, det, dot, eye, mm, mv, rank, scale, transpose
from src.kinematics import (
    ORIGIN, RIGHT, TOOL, Z, ZERO, analytical, cayley, euler_map, forward,
    neg, poe, projector, rotation, ry, rz, solve, turn,
)

DATA = Path(__file__).resolve().parents[1] / "data" / "certificates.jsonl"
A, B = cayley(Q(1, 2)), cayley(Q(1, 3))
# Each row fixes yaw, arm pitch, elbow, desired tool inclination and final twist.
CASES = (
    (A, ZERO, B, A, B),
    (neg(B), A, neg(A), B, neg(A)),
    (B, neg(B), RIGHT, neg(B), RIGHT),
    (neg(A), B, A, RIGHT, A),
)


def block(pose):
    r, p = pose
    return tuple(row + (v,) for row, v in zip(r, p, strict=True))


def measured(q, case, index):
    """Compute the per-solution certificate including a concrete power pairing."""
    n = len(q)
    pose, j = forward(q)
    check(poe(q) == pose, "DH and PoE disagree")
    analytic = analytical(q, pose[0], j)
    task = j[:min(n, 6)]
    w2 = det(mm(task, transpose(task)))
    check(w2 > 0, "unexpected rank loss")
    if n <= 6:
        # Closed-form volume factors at the wrist center.
        volume = 6 * q[1][1]
        if n >= 3:
            reach = 3*q[1][0] + 2*turn(q[1], q[2])[0]
            volume = 6 * q[2][1] * reach
        if n == 6:
            volume *= q[4][1]
        check(w2 == volume**2, "manipulability factorization")
    wrench = tuple(Q((-1)**k * (k + index + 1), k + 2) for k in range(6))
    rates = tuple(Q(k - case - 1, k + 1) for k in range(n))
    tau = mv(transpose(j), wrench)
    twist = mv(j, rates)
    power = dot(wrench, twist)
    check(power == dot(rates, tau), "power mismatch")
    # The six basis wrenches and n basis velocities span the bilinear identity.
    for f in eye(6):
        for v in eye(n):
            check(dot(f, mv(j, v)) == dot(mv(transpose(j), f), v), "basis work")
    rec = {
        "id": f"{n}r-{case}-{index}", "kind": "regular", "n": n, "q": q,
        "pose": block(pose), "J": j, "analytic": analytic, "w2": w2,
        "task_rows": len(task),
        "wrench": wrench, "rates": rates, "tau": tau, "twist": twist, "power": power,
    }
    if n == 7:
        pn = projector(j)
        check(mm(pn, pn) == transpose(pn) == pn, "orthogonal projector")
        check(rank(pn) == 1 and mm(j, pn) == ((0,) * 7,) * 6, "projector image")
        motion = mv(pn, rates)
        check(any(motion) and not any(mv(j, motion)), "self-motion")
        check(dot(tau, motion) == 0, "self-motion work")
        rec.update(projector=pn, self_motion=motion)
    return rec


def regular():
    for case, (yaw, pitch, elbow, inclination, roll) in enumerate(CASES, 1):
        # Generate targets in closed form, independently of the DH/PoE code.
        double = turn(pitch, elbow)
        reach = 3*pitch[0] + 2*double[0]
        lift = 3*pitch[1] + 2*double[1]
        center = (reach*yaw[0], reach*yaw[1], 1 + lift)
        # A tool normal perpendicular to the arm plane gives a second family.
        azimuth = turn(yaw, RIGHT) if case == 4 else yaw
        r = mm(mm(rz(azimuth), ry(inclination)), rz(roll))
        tip = add(center, scale(TOOL, mv(r, Z)))
        for n, p, orientation in ((2, (reach, lift, 0), None), (3, center, None), (6, tip, r)):
            branches = solve(n, p, orientation)
            check(len(branches) == len(set(branches)) == {2: 2, 3: 4, 6: 8}[n],
                  "incomplete or duplicate IK")
            for i, q in enumerate(branches, 1):
                rec = measured(q, case, i)
                actual = tuple(row[:3] for row in rec["pose"])
                check(tuple(row[3] for row in rec["pose"]) == p, "IK position residual")
                if n == 6:
                    check(actual == r, "IK orientation residual")
                else:
                    check(solve(n, p, actual) == (q,), "full pose filter")
                signs = {"elbow": "+" if q[1 if n == 2 else 2][1] > 0 else "-"}
                if n >= 3:
                    signs["shoulder"] = "+" if dot(center[:2], q[0]) > 0 else "-"
                if n == 6:
                    signs["wrist"] = "+" if q[4][1] > 0 else "-"
                rec.update(branch=signs, target=block((r, p)) if n == 6 else p)
                yield rec
        yield measured((yaw, pitch, elbow, A, B, neg(B), A), case, 1)


def qmul(a, b):
    """Hamilton product, scalar first."""
    s, u = a[0], a[1:]
    t, v = b[0], b[1:]
    return (s*t - dot(u, v),) + add(add(scale(s, v), scale(t, u)), cross(u, v))


def quaternion(axis, half):
    return (half[0],) + scale(half[1], axis)


def quaternion_matrix(q):
    check(dot(q, q) == 1, "unit quaternion")
    conjugate = (q[0],) + scale(-1, q[1:])
    cols = [qmul(qmul(q, (0,) + e), conjugate)[1:] for e in eye(3)]
    return rotation(transpose(cols))


def gimbal():
    a, c = turn(A, A), turn(B, B)
    regular_map, locked = euler_map(a, B), euler_map(a, ZERO)
    null, missing = (1, 0, -1), a + (0,)
    check(rank(regular_map) == 3 and rank(locked) == 2, "ZYZ ranks")
    check(mv(locked, null) == mv(transpose(locked), missing) == ORIGIN, "ZYZ nulls")
    arm = (A, B, A)
    q = arm + (a, ZERO, c)
    pose, j = forward(q)
    check(pose == poe(q) == forward(arm + (turn(a, c), ZERO, ZERO))[0], "pole fibers")
    check(rank(forward(arm + (a, B, c))[1]) == 6 and rank(j) == 5, "physical wrist rank")
    check(not any(mv(j, ORIGIN + null)), "wrist self-motion")
    quat = qmul(quaternion(Z, A), quaternion(Z, B))
    check(quaternion_matrix(quat) == mm(rz(a), rz(c)), "quaternion composition")
    # Map arbitrary spatial angular velocity to the unit sphere's tangent space.
    h = transpose([scale(Q(1, 2), qmul((0,) + e, quat)) for e in eye(3)])
    check(mv(transpose(h), quat) == ORIGIN and rank(h) == 3, "quaternion tangent")
    check(mm(transpose(h), h) == tuple(scale(Q(1, 4), row) for row in eye(3)),
          "quaternion metric")
    check(rank(mm(h, locked)) == 2, "representation cannot restore a lost wrist axis")
    return {
        "id": "zyz-pole", "kind": "gimbal", "q": q, "pose": block(pose),
        "regular_map": regular_map, "locked_map": locked, "null_rate": null,
        "missing_omega": missing, "J": j, "quaternion": quat, "tangent": h,
    }


def obstructions():
    for name, elbow in (("outer", ZERO), ("inner", (-1, 0))):
        q = (A, elbow)
        pose, jac = forward(q)
        j = jac[:2]
        w2 = det(mm(j, transpose(j)))
        check(w2 == 0 and rank(j) == 1, "elbow rank")
        check(dot(A, A) == 1 and mv(transpose(j), A) == (0, 0), "radial null")
        check(solve(2, pose[1]) == (q,), "merged elbow branches")
        yield {"id": f"elbow-{name}", "kind": "elbow", "q": q, "J": j,
               "position": pose[1], "left_null": A, "w2": w2}
    for name, distance in (("outer", Q(51, 10)), ("inner", Q(9, 10))):
        offset = scale(distance, A + (0,))
        norm2 = dot(offset, offset)
        check(norm2 > 25 if name == "outer" else norm2 < 1, "triangle inequality")
        for n in (2, 3, 6):
            p = offset if n == 2 else add(offset, Z)
            if n == 6:
                p = add(p, scale(TOOL, Z))
            check(not solve(n, p, eye(3) if n == 6 else None), "outside workspace")
            rec = {"id": f"unreachable-{n}r-{name}", "kind": "unreachable",
                   "n": n, "position": p, "distance2": norm2, "bounds2": (1, 25)}
            if n == 6:
                rec.update(orientation=eye(3), wrist_center=add(offset, Z))
            yield rec
    yield gimbal()


def encode(value):
    if isinstance(value, (int, Q)):
        return str(value)
    if isinstance(value, tuple):
        return [encode(x) for x in value]
    return value


def records():
    for rec in chain(regular(), obstructions()):
        yield {k: v if k in ("n", "task_rows") else encode(v) for k, v in rec.items()}
    yield from drift.records()


def line(rec):
    return (json.dumps(rec, sort_keys=True, separators=(",", ":"), allow_nan=False)
            + "\n").encode("ascii")


def verify(stream, expected=None):
    """Pin the entire ordered corpus. Recompute the reference before calling.

    Byte comparison to canonical lines also rejects duplicate keys, extra
    records, scalar coercions, alternate fraction forms and overlong lines.
    """
    if expected is None:
        expected = records()
    for rec in expected:
        canonical = line(rec)
        if stream.readline(len(canonical) + 1) != canonical:
            raise ValueError(f"certificate mismatch at {rec['id']}")
    check(not stream.read(1), "trailing data")


def main():
    import argparse
    from collections import Counter

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", nargs="?", default=DATA, type=Path)
    parser.add_argument("--write", action="store_true", help="regenerate the canonical corpus")
    args = parser.parse_args()
    expected = list(records())
    check(len(set(r["id"] for r in expected)) == len(expected), "duplicate identifier")
    if args.write:
        args.path.write_bytes(b"".join(map(line, expected)))
    with args.path.open("rb") as stream:
        verify(stream, expected)
    counts = Counter(rec["kind"] for rec in expected)
    print(f"records={len(expected)}", *(f"{k}={v}" for k, v in counts.items()))


if __name__ == "__main__":
    main()
