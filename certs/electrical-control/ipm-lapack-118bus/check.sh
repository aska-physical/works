#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
ulimit -v 143360
sha256sum --check --strict SHA256SUMS
python3 -I -B - <<'PY'
import ast
from pathlib import Path

for path in Path(".").glob("*.py"):
    tree = ast.parse(path.read_bytes())
    if any(isinstance(node, ast.Assert) for node in ast.walk(tree)):
        raise RuntimeError(f"Removable check in {path}")
PY
for mode in plain optimised warnings; do
    case "$mode" in
        plain)     flags=(-I -B) ;;
        optimised) flags=(-I -O -B) ;;
        warnings)  flags=(-I -B -W error) ;;
    esac
    python3 "${flags[@]}" exact.py | cmp - exact.json
    printf 'exact.py %s OK\n' "${flags[*]}"
done
