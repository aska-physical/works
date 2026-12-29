#!/usr/bin/env bash
# End-to-end verification script for Power-Grid & Kuramoto Wilkinson-Tube Guard.
# Usage:
#   bash check.sh                     # Core parity, hygiene, and 20/20 mutations
#   bash check.sh --with-bench        # Also verify 50k C11 throughput & dyadic Bareiss
#   bash check.sh --with-lean         # Also verify Lean 4.36.0 + leanchecker --fresh
#   bash check.sh --with-bench --with-lean
set -euo pipefail

export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1

WITH_BENCH=0
WITH_LEAN=0
for arg in "$@"; do
  case "$arg" in
    --with-bench) WITH_BENCH=1 ;;
    --with-lean)  WITH_LEAN=1 ;;
    *)
      echo "Unknown flag: $arg" >&2
      exit 2
      ;;
  esac
done

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRATCH_PARENT="/var/tmp"
if [ ! -d "$SCRATCH_PARENT" ] || [ ! -w "$SCRATCH_PARENT" ]; then
  SCRATCH_PARENT="${TMPDIR:-/tmp}"
fi
WORK="$(mktemp -d "${SCRATCH_PARENT%/}/pg_wilkinson_check_XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

echo "=== [1/6] SHA256SUMS integrity check ==="
if [ -f "$ROOT/SHA256SUMS" ]; then
  (cd "$ROOT" && sha256sum -c SHA256SUMS)
else
  echo "SKIP: SHA256SUMS not present yet."
fi

echo "=== [2/6] Static hygiene scan (zero-float exact oracles, zero bare assert, JSON size < 700 KiB) ==="
python3 -I -B - "$ROOT" << 'PY'
import re
import sys
from pathlib import Path

root = Path(sys.argv[1])

# 1. Exact C11 oracle files: zero floats, zero heap allocators, zero assert
for rel in ("c/exact_bigint.h", "c/exact_oracle.h", "c/exact_oracle.c"):
    src = (root / rel).read_text(encoding="utf-8")
    code = re.sub(r"/\*.*?\*/", "", src, flags=re.S)
    code = re.sub(r"//.*", "", code)
    hits = re.findall(r"\b(float|double|math\.h|assert\.h|assert|malloc|calloc|realloc|free)\b", code)
    if hits:
        raise RuntimeError(f"Forbidden token in {rel}: {hits}")

# 2. Exact Python oracle: zero floats, zero bare asserts
py_exact = (root / "python/exact_oracle.py").read_text(encoding="utf-8")
for idx, line in enumerate(py_exact.splitlines(), 1):
    s = line.strip()
    if s.startswith("#"):
        continue
    if re.search(r"\bfloat\s*\(", s):
        raise RuntimeError(f"Forbidden float() in python/exact_oracle.py:{idx}")

# 3. All Python files: zero bare assert statements
import ast
for p in sorted((root / "python").glob("*.py")) + sorted((root / "tests").glob("*.py")):
    tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            raise RuntimeError(f"Bare assert found in {p.relative_to(root)}:{node.lineno}")

# 4. All JSON files < 700 KiB
for p in sorted(root.rglob("*.json")):
    sz = p.stat().st_size
    if sz >= 700 * 1024:
        raise RuntimeError(f"JSON file exceeds 700 KiB: {p.relative_to(root)} ({sz} bytes)")

# 5. Lean static hygiene: zero sorry, axiom, omega, native_decide, unsafe, partial, implemented_by
lean_src = (root / "lean/PowerGridKuramotoCerts.lean").read_text(encoding="utf-8")
lean_code = re.sub(r"/-.*?-/", "", lean_src, flags=re.S)
lean_code = re.sub(r"--.*", "", lean_code)
lean_hits = re.findall(r"\b(sorry|axiom|omega|native_decide|unsafe|partial|implemented_by)\b", lean_code)
if lean_hits:
    raise RuntimeError(f"Forbidden Lean token: {lean_hits}")

print("PASS: static hygiene verified (zero-float exact C11/Python, 0 bare asserts, JSONs < 700 KiB, clean Lean).")
PY

echo "=== [3/6] Build ISO C11 binaries (strict -ffp-contract=off, FMA -ffp-contract=fast, ASan+UBSan) ==="
gcc -std=c11 -O2 -ffp-contract=off -Wall -Wextra -Werror -Wpedantic \
  "$ROOT/c/exact_oracle.c" "$ROOT/c/wilkinson_guard.c" "$ROOT/c/powergrid_cli.c" \
  -lm -o "$WORK/powergrid_cli_strict"

gcc -std=c11 -O2 -ffp-contract=fast -Wall -Wextra -Werror -Wpedantic \
  "$ROOT/c/exact_oracle.c" "$ROOT/c/wilkinson_guard.c" "$ROOT/c/powergrid_cli.c" \
  -lm -o "$WORK/powergrid_cli_fma"

gcc -std=c11 -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -Wall -Wextra -Werror -Wpedantic \
  "$ROOT/c/exact_oracle.c" "$ROOT/c/wilkinson_guard.c" "$ROOT/c/powergrid_cli.c" \
  -lm -o "$WORK/powergrid_cli_san"

echo "=== [4/6] 5-Way R4 bit-exact parity across 4,000 instances (Python -I -B / -I -O -B / -I -B -W error + C11 strict/FMA/ASan+UBSan) ==="
BENCH_FLAG=""
if [ "$WITH_BENCH" -eq 1 ]; then
  BENCH_FLAG="--with-bench"
fi

python3 -I -B "$ROOT/python/run_suite.py" \
  --c-strict "$WORK/powergrid_cli_strict" \
  --c-fma "$WORK/powergrid_cli_fma" \
  --c-san "$WORK/powergrid_cli_san" \
  --digest-path "$ROOT/results/parity_stream_digest.json" \
  $BENCH_FLAG

python3 -I -O -B "$ROOT/python/run_suite.py" \
  --c-strict "$WORK/powergrid_cli_strict" \
  --digest-path "$ROOT/results/parity_stream_digest.json"

python3 -I -B -W error "$ROOT/python/run_suite.py" \
  --c-strict "$WORK/powergrid_cli_strict" \
  --digest-path "$ROOT/results/parity_stream_digest.json"

echo "=== [5/6] 12/12 edge cases + 20/20 strict source mutations across 3 Python modes ==="
for pyflags in "-I -B" "-I -O -B" "-I -B -W error"; do
  echo "--- mutation suite under python3 $pyflags ---"
  python3 $pyflags "$ROOT/tests/test_mutations.py" --c-strict "$WORK/powergrid_cli_strict"
done

if [ "$WITH_LEAN" -eq 1 ]; then
  echo "=== [6/6] Lean 4.36.0 pure-Init build + leanchecker --fresh + 35-theorem axiom audit ==="
  LEAN_WORK="$WORK/lean_build"
  mkdir -p "$LEAN_WORK"
  cp "$ROOT/lean/lean-toolchain" "$ROOT/lean/lakefile.toml" \
     "$ROOT/lean/PowerGridKuramotoCerts.lean" "$ROOT/lean/VerifyAxioms.lean" \
     "$LEAN_WORK/"

  LEANCHECKER_BIN="${LEANCHECKER:-}"
  if [ -z "$LEANCHECKER_BIN" ]; then
    if command -v leanchecker >/dev/null 2>&1; then
      LEANCHECKER_BIN="$(command -v leanchecker)"
    elif [ -x "${HOME}/.local/bin/leanchecker" ]; then
      LEANCHECKER_BIN="${HOME}/.local/bin/leanchecker"
    fi
  fi

  (
    cd "$LEAN_WORK"
    export LAKE_JOBS=1
    export LEAN_NUM_THREADS=1
    lake build
    if [ -n "$LEANCHECKER_BIN" ] && [ -x "$LEANCHECKER_BIN" ]; then
      LEAN_PATH=".lake/build/lib/lean" "$LEANCHECKER_BIN" --fresh PowerGridKuramotoCerts
      LEAN_PATH=".lake/build/lib/lean" "$LEANCHECKER_BIN" --fresh VerifyAxioms
    else
      echo "WARN: leanchecker binary not found in PATH; skipping external kernel replay." >&2
    fi
    AXIOM_OUT="$(lake env lean VerifyAxioms.lean 2>&1)"
    echo "$AXIOM_OUT"
    python3 -I -B - "$AXIOM_OUT" << 'PY'
import re, sys
text = sys.argv[1]
lines = [l.strip() for l in text.splitlines() if "depends on axioms:" in l or "does not depend on any axioms" in l]
if len(lines) < 35:
    raise RuntimeError(f"Expected >= 35 audited theorems, found {len(lines)}")
for line in lines:
    if "does not depend on any axioms" in line:
        continue
    m = re.search(r"depends on axioms:\s*\[([^\]]*)\]", line)
    if not m:
        raise RuntimeError(f"Unparseable axiom line: {line}")
    axioms = {tok.strip() for tok in m.group(1).split(",") if tok.strip()}
    bad = axioms - {"propext"}
    if bad:
        raise RuntimeError(f"Disallowed axioms {bad} in: {line}")
print(f"PASS: {len(lines)} theorems audited with axioms subset of {{propext}}.")
PY
  )
else
  echo "=== [6/6] Lean check skipped (pass --with-lean to enable) ==="
fi

echo "ALL CHECKS PASSED."
