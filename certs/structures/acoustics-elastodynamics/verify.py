"""Replay the catalogue against the supplied file or print canonical JSON lines."""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
from elasticerts.native import Native, PATHS
from elasticerts.records import CORPUS, replay, verify
from elasticerts.roundoff import contrasts, locking


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", nargs="?", type=Path, default=CORPUS)
    parser.add_argument("--emit", action="store_true", help="write regenerated corpus to stdout")
    args = parser.parse_args()
    native = Native()
    if args.emit:
        sys.stdout.buffer.writelines(replay(native))
        return
    try:
        with args.file.open("rb") as stream:
            count = verify(stream, replay(native))
    except (ValueError, OSError) as exc:
        raise SystemExit(str(exc)) from exc
    print(f"verified {count} certificates, paths {', '.join(PATHS[p] for p in native.paths)}")
    for name, case in contrasts().items():
        print(name, f"stable={case['stable']} cholesky={case['cholesky']}",
              f"pivot[{case['pivot_index']}]={case['exact_pivot']}",
              f"binary64={case['rounded_pivot']}")
    patch = locking()
    print(f"lambda={patch['lam']} binary64 drift={float(patch['drift']):.9f}",
          f"projection amplitude={patch['amplitude']}")


if __name__ == "__main__":
    main()
