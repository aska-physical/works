#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
ulimit -v 143360
sha256sum --check --strict SHA256SUMS
for script in *.py; do
    python3 -I -B - "$script" <<'PY'
import ast
from pathlib import Path
import sys

path = Path(sys.argv[1])
if any(isinstance(node, ast.Assert) for node in ast.walk(ast.parse(path.read_bytes()))):
    raise RuntimeError(f"Removable check in {path}")
PY
    for mode in plain optimised warnings; do
        case "$mode" in
            plain)     flags=(-I -B) ;;
            optimised) flags=(-I -O -B) ;;
            warnings)  flags=(-I -B -W error) ;;
        esac
        python3 "${flags[@]}" "$script" | cmp - "${script%.py}.json"
        printf '%s %s OK\n' "$script" "${flags[*]}"
    done
done
