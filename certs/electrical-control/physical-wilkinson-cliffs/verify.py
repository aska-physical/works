"""Check a canonical small receipt against the panel and independently replay its exact cuts."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import os
import runpy
import stat
import sys

HERE = Path(__file__).resolve().parent
CAP = 1 << 20


def read(path):
    path = Path(path)
    flags = os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK
    directory = os.open(path.anchor or ".", flags | os.O_DIRECTORY)
    try:
        for name in path.parts[int(path.is_absolute()):-1]:
            child = os.open(name, flags | os.O_DIRECTORY, dir_fd=directory)
            os.close(directory)
            directory = child
        fd = os.open(path.name, flags, dir_fd=directory)
    finally:
        os.close(directory)
    try:
        if not stat.S_ISREG(os.fstat(fd).st_mode):
            raise ValueError("not regular")
        result = bytearray()
        while len(result) <= CAP:
            chunk = os.read(fd, min(65536, CAP+1-len(result)))
            if not chunk:
                return bytes(result)
            result.extend(chunk)
        raise ValueError("oversize")
    finally:
        os.close(fd)


def receipt():
    raw = read(HERE/"panel.json")
    record = {"panel_sha256": sha256(raw).hexdigest(), "version": 1}
    for p, block in json.loads(raw).items():
        for name in ("full", "reduced", "assembled"):
            g = block["grid"]["counts"][name]
            for k in ("storage", "eig", "chol"):
                record[f"p{p}_{name}_{k}"] = g[k+"_alarm"]+g[k+"_miss"]
        orbit = Counter(block["pos"]["counts"])+Counter(block["state"]["counts"])
        for key in ("never", "window", "late", "storage_alarm", "negative", "shifted", "joint_later"):
            record[f"p{p}_{key}"] = orbit[key]
        for method in ("euler", "rk4", "midpoint"):
            ref, once, actual = block["swing"][method]
            record[f"p{p}_{method}_native"] = sum(x != y for x, y in zip(ref, actual, strict=True))
    return record


def same(x, y):
    if x != y:
        raise ValueError("certificate mismatch")


def validate(candidate):
    expected = receipt()
    same(type(candidate), dict)
    same(list(map(type, candidate)), [str]*len(expected))
    same(set(candidate), set(expected))
    for key, x in expected.items():
        same(type(candidate[key]), type(x))
        same(candidate[key], x)


def crosscheck():
    suite = runpy.run_path(str(HERE/"reference.py"))
    edges = {int(k): v for k, v in json.loads(read(HERE/"incidence.json")).items()}
    counter = Counter()
    for tag, a, b in suite["replay"](json.loads(read(HERE/"panel.json")), edges):
        same(a, b)
        counter[tag] += 1
    same([counter[k] for k in ("grid", "onset", "raw", "tie", "after", "shift")],
         [180, 120, 480, 480, 480, 480])


def main(args):
    canonical = (json.dumps(receipt(), sort_keys=True, indent=2)+"\n").encode()
    if args:
        same(len(args), 2)
        same(args[0], "--check")
        raw = read(args[1])
        same(raw, canonical)
        validate(json.loads(raw))
        print("canonical receipt matches panel")
    else:
        crosscheck()
        sys.stdout.buffer.write(canonical)


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except (ValueError, OSError):
        sys.exit("invalid receipt or experiment")
