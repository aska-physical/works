"""Exercise the file boundary of each native build."""

from pathlib import Path
from struct import Struct, pack, pack_into
import subprocess
import sys
import tempfile


HEADER = Struct("<8sII")
SIZES = (1, 7, 8, 15, 16, 17, 33, 63, 64, 65)
BOUNDS = [
    (field, lo, hi)
    for names, lo, hi in (
        ("P", 8, 64), ("Q", 8, 72), ("M", 1, 4), ("C2", 1, 544), ("B1", 1, 3072), ("B2", 1, 3456),
        ("A B", 1, 2000), ("OS OC OD", 1, 400), ("V1", 1, 512), ("V2", -512, -1),
        ("T1", 1, 25000), ("T2", 1, 28000), ("X", -169, 169), ("W", 1, 4096), ("WIDTH", 1, 32),
        ("Y J", 1, 31), ("K", 16, 48), ("ALLOW", 1, 1024), ("E", 1, 640),
        ("H", 1, 3600), ("FORM", 3187600, 3187700), ("SUN RING PLANET", 1, 128),
        ("NP", 2, 6), ("WS WR WC TS TR TC", -4096, 4096),
    )
    for field in names.split()
]


def subset(source, n):
    magic, fields, rows = HEADER.unpack_from(source)
    if (magic, fields, rows) != (b"GEARv001", len(BOUNDS), 65551):
        raise ValueError("unexpected source table header")
    if len(source) != HEADER.size + 4 * (fields + 1) * rows:
        raise ValueError("unexpected source table length")
    # Retain the first n entries of every column, including the oracle output.
    return HEADER.pack(magic, fields, n) + b"".join(
        source[start:start + 4 * n]
        for start in range(HEADER.size, len(source), 4 * rows)
    )


def cases(source):
    for n in SIZES:
        yield f"{n} valid rows", subset(source, n), 0, "0 differing bits"

    n = 17
    good = subset(source, n)
    header_error = "invalid table header"
    yield "short header", good[:15], 2, header_error
    yield "wrong magic", b"!" + good[1:], 2, header_error
    yield "field count", good[:8] + pack("<I", len(BOUNDS) + 1) + good[12:], 2, header_error
    for count in (0, 1048577):
        yield f"rows {count}", good[:12] + pack("<I", count) + good[16:], 2, header_error
    for cut in (1, 4 * n + 1):
        yield f"short by {cut}", good[:-cut], 2, "invalid table length"
    yield "trailing byte", good + b"!", 2, "invalid table length"
    for column, (name, lo, hi) in enumerate(BOUNDS):
        for invalid in (lo - 1, hi + 1):
            bad = bytearray(good)
            pack_into("<i", bad, HEADER.size + 4 * (column * n + n - 1), invalid)
            yield f"{name} = {invalid}", bad, 2, "invalid field value"
    for bit in (0, 31):
        bad = bytearray(good)
        bad[-4 + bit // 8] ^= 1 << (bit % 8)
        yield f"wrong result bit {bit}", bad, 1, "mismatch at row 16"


def check(driver, source, path):
    rejected = 0
    for name, data, code, message in cases(source):
        path.write_bytes(data)
        run = subprocess.run([driver, "verify", path], capture_output=True,
                             text=True, timeout=15, check=False)
        diagnostic = run.stderr if code else run.stdout
        clean = all(line.endswith(" unavailable") or
                    (code == 2 and line.startswith(message)) or
                    (code == 1 and (message in line or line == "1 differing bits"))
                    for line in run.stderr.splitlines())
        if run.returncode != code or message not in diagnostic or not clean:
            raise RuntimeError(f"{driver} {name}, exit {run.returncode}\n"
                               f"{run.stdout}{run.stderr}")
        rejected += code != 0
    print(f"{driver.name}  {len(SIZES)} valid sizes, {rejected} invalid fixtures rejected")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit("expected a table and two native builds")
    table = Path(sys.argv[1]).read_bytes()
    with tempfile.TemporaryDirectory() as directory:
        for executable in sys.argv[2:]:
            check(Path(executable).resolve(), table, Path(directory) / "fixture.bin")
