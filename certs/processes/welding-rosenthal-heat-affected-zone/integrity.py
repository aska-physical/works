"""Seal the complete source and certificate set, excluding build products."""

import argparse
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def manifest():
    files = []
    for folder in (ROOT, ROOT / "native", ROOT / "certificates"):
        for path in folder.iterdir():
            name = path.relative_to(ROOT).as_posix()
            if name in {".git", "SHA256SUMS", "native", "native/build", "certificates"}:
                continue
            if path.is_symlink() or not path.is_file():
                raise ValueError(f"unexpected file type for {name}")
            files.append((name, sha256(path.read_bytes()).hexdigest()))
    return "".join(f"{digest}  {name}\n" for name, digest in sorted(files)).encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = manifest()
    path = ROOT / "SHA256SUMS"
    if args.write:
        path.write_bytes(data)
    if path.read_bytes() != data:
        raise SystemExit("SHA256SUMS differs from the regenerated manifest")
    print(f"SHA256SUMS matched {len(data.splitlines())} files byte for byte")


if __name__ == "__main__":
    main()
