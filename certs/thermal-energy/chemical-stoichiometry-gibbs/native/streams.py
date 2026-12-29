"""Exercise the native reader and full-width arithmetic from an external process."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

BUILD = Path(__file__).resolve().parents[1] / "build"


def wide():
    # Rotate edge values through all SIMD lanes and across batch boundaries.
    q = 2**31
    limit = 2**63 - 1
    for i in range(2057):
        a = q + i
        b = q + 2057 - i
        sign = 1 if i % 2 else -1
        x, y = sign*a, -b
        yield ["L", x*y, x, *([0]*7), y, *([0]*7)]
        yield ["R", 0, y, x, *([0]*6), x, -y, *([0]*6)]
        yield ["M", a*sign*b, a, *([0]*7), limit-b+sign*b, *([0]*7), limit-b, *([0]*7)]
        yield ["J", a*b-limit, a, 1, b, 1, 1, limit, 1, 1]


def faults(rows):
    for tag in b"LRMJ":
        line = next(row for row in rows.splitlines() if row[0] == tag)
        parts = line.split()
        parts[1] = str(int(parts[1])+1).encode()
        yield rows.replace(line+b"\n", b" ".join(parts)+b"\n", 1)
        yield b"\n".join(row for row in rows.splitlines() if row[0] != tag)+b"\n"
    for invalid in (b"L 0 1\n", b"T 1\n", b"J 0 1 1 1 1 1 1 1 1 1\n",
                    b"J 9223372036854775808 1 1 1 1 1 1 1 1\n", b"M 0\x00 0\n",
                    b"J 0 1 1 1 1 1 1 1 1", b"R "*513+b"\n"):
        yield rows+invalid


def main():
    rows = b"".join((" ".join(map(str, row))+"\n").encode() for row in wide())
    with TemporaryDirectory(dir=BUILD) as temp:
        path = Path(temp) / "stream"
        for program in ("engine", "sanitize"):
            def execute(data):
                path.write_bytes(data)
                return run([BUILD / program, "--rows", path], capture_output=True, check=False)

            result = execute(rows)
            if result.returncode or result.stderr:
                raise RuntimeError(result.stderr)
            print(result.stdout.decode().strip())
            rejected = 0
            for bad in faults(rows):
                result = execute(bad)
                if (result.returncode != 1 or not result.stderr.startswith(b"native: ")
                        or len(result.stderr.splitlines()) != 1):
                    raise RuntimeError(f"{program} failed corruption test {rejected}: {result}")
                rejected += 1
            print(f"{program} stream mutations rejected={rejected}")


if __name__ == "__main__":
    main()
