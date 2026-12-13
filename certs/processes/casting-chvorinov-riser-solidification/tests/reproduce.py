"""Run from the repository root. Only --write may update the published data."""

from pathlib import Path
import runpy
import sys

oracle = runpy.run_path("oracle.py")
table, report = oracle["batch"]()
records = oracle["records"](report)
batch = Path("build/batch.bin")
args = sys.argv[1:]
if args == ["--write"]:
    Path("certificates").mkdir(exist_ok=True)
    for name, data in records.items():
        Path(name).write_bytes(data)
elif args not in (["--stage"], ["--compare"]):
    raise SystemExit("expected --stage, --compare or --write")
oracle["check"](records)
expected = {Path(p) for p in records if p.endswith(".json")}
if set(Path("certificates").iterdir()) != expected:
    raise SystemExit("unexpected certificate directory contents")
if args == ["--compare"]:
    if table != batch.read_bytes():
        raise SystemExit("batch bytes differ")
else:
    batch.write_bytes(table)
print(f"Six certificates, SHA256SUMS, {report['rows']} rows, "
      f"{report['masks']} masks, SHA-256 {report['sha256']}")
