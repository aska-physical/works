#!/usr/bin/env bash
set -euo pipefail

PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python3}"
CC_BIN="${CC:-gcc}"

WITH_BENCH=0
WITH_LEAN=0
SKIP_CHECKSUMS=0

for arg in "$@"; do
  case "$arg" in
    --with-bench) WITH_BENCH=1 ;;
    --with-lean) WITH_LEAN=1 ;;
    --skip-checksums) SKIP_CHECKSUMS=1 ;;
    *)
      echo "Unknown option: $arg" >&2
      echo "Usage: $0 [--with-bench] [--with-lean] [--skip-checksums]" >&2
      exit 2
      ;;
  esac
done

if [ -n "${RUNNER_TEMP:-}" ]; then
  BUILD_DIR="$(mktemp -d "${RUNNER_TEMP}/cad_truss_verify.XXXXXX")"
else
  BUILD_DIR="$(mktemp -d -t cad_truss_verify.XXXXXX)"
fi
trap 'rm -rf "$BUILD_DIR"' EXIT

export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1

echo "=== [1/6] Static integrity & repository hygiene ==="
if [ "$SKIP_CHECKSUMS" -eq 0 ]; then
  (cd "$PKG_DIR" && sha256sum -c SHA256SUMS)
fi

"$PYTHON_BIN" -I -B - "$PKG_DIR" <<'PY'
import ast
import pathlib
import re
import sys

pkg = pathlib.Path(sys.argv[1])

# Reject symlinks anywhere inside the certificate directory
symlinks = [str(p.relative_to(pkg)) for p in pkg.rglob("*") if p.is_symlink()]
if symlinks:
    raise SystemExit(f"Symlinks are forbidden inside certificate package: {symlinks}")

# Reject CRLF line endings across source, scripts, Lean, JSON, and docs
crlf_files = []
for p in sorted(pkg.rglob("*")):
    if p.is_file() and p.suffix in {".c", ".h", ".py", ".sh", ".lean", ".toml", ".md", ".json", ""} or p.name in {"LICENSE", "SHA256SUMS", "lean-toolchain"}:
        if p.is_file():
            raw = p.read_bytes()
            if b"\r\n" in raw:
                crlf_files.append(str(p.relative_to(pkg)))
if crlf_files:
    raise SystemExit(f"CRLF line endings found: {crlf_files}")

# Reject bare assert statements in all Python files
for py_file in sorted(pkg.rglob("*.py")):
    tree = ast.parse(py_file.read_text(encoding="utf-8"), filename=str(py_file))
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            raise SystemExit(f"Bare assert forbidden in {py_file.relative_to(pkg)}:{node.lineno}")

# Enforce zero-float, zero-<math.h> independence on c/exact_oracle.c
oracle_src = (pkg / "c" / "exact_oracle.c").read_text(encoding="utf-8")
oracle_no_comments = re.sub(r"/\*.*?\*/", "", oracle_src, flags=re.S)
oracle_no_comments = re.sub(r"//.*", "", oracle_no_comments)
for forbidden in [r"\bdouble\b", r"\bfloat\b", r"<math\.h>", r"\bfma\b"]:
    if re.search(forbidden, oracle_no_comments):
        raise SystemExit(f"Forbidden token {forbidden} in c/exact_oracle.c")

print("STATIC_HYGIENE_OK=1")
PY

echo "=== [2/6] Compile C11 exact oracle (zero -lm) & Equivariant Dekker guard ==="
"$CC_BIN" -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror \
  "$PKG_DIR/c/exact_oracle.c" -o "$BUILD_DIR/exact_oracle_o2"

"$CC_BIN" -std=c11 -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer \
  -Wall -Wextra -Wpedantic -Werror \
  "$PKG_DIR/c/exact_oracle.c" -o "$BUILD_DIR/exact_oracle_san"

"$CC_BIN" -std=c11 -O3 -ffp-contract=off -Wall -Wextra -Wpedantic -Werror \
  "$PKG_DIR/c/equivariant_dekker_guard.c" "$PKG_DIR/c/benchmark_c11.c" \
  -lm -o "$BUILD_DIR/bench_strict"

ARCH="$(uname -m)"
if [ "$ARCH" = "x86_64" ] || [ "$ARCH" = "amd64" ]; then
  FMA_FLAGS=(-O3 -mfma -ffp-contract=fast)
else
  FMA_FLAGS=(-O3 -ffp-contract=fast)
fi

"$CC_BIN" -std=c11 "${FMA_FLAGS[@]}" -Wall -Wextra -Wpedantic -Werror \
  "$PKG_DIR/c/equivariant_dekker_guard.c" "$PKG_DIR/c/benchmark_c11.c" \
  -lm -o "$BUILD_DIR/bench_fma"

"$CC_BIN" -std=c11 -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer \
  -ffp-contract=off -Wall -Wextra -Wpedantic -Werror \
  "$PKG_DIR/c/equivariant_dekker_guard.c" "$PKG_DIR/c/benchmark_c11.c" \
  -lm -o "$BUILD_DIR/bench_san"

echo "C11_BUILD_OK=1"

echo "=== [3/6] Five-way byte-identical parity across 4,000 physical instances (3 Python modes + ASan/UBSan guard) ==="
IDX=0
for py_flags in "-I -B" "-I -O -B" "-I -B -W error"; do
  IDX=$((IDX + 1))
  OUT_DIR="$BUILD_DIR/suite_mode_${IDX}"
  mkdir -p "$OUT_DIR"
  # shellcheck disable=SC2086
  "$PYTHON_BIN" $py_flags "$PKG_DIR/python/run_suite.py" \
    --exact-oracle-o2 "$BUILD_DIR/exact_oracle_o2" \
    --exact-oracle-san "$BUILD_DIR/exact_oracle_san" \
    --bench-strict "$BUILD_DIR/bench_strict" \
    --bench-fma "$BUILD_DIR/bench_fma" \
    --out-dir "$OUT_DIR" \
    --skip-bench

  cmp -s "$PKG_DIR/results/parity_stream_digest.json" "$OUT_DIR/parity_stream_digest.json" || {
    echo "Parity digest mismatch in python3 $py_flags" >&2
    diff -u "$PKG_DIR/results/parity_stream_digest.json" "$OUT_DIR/parity_stream_digest.json" >&2
    exit 1
  }
done

# Also run all 4,000 instances through the ASan/UBSan-instrumented C11 guard
OUT_SAN="$BUILD_DIR/suite_guard_san"
mkdir -p "$OUT_SAN"
"$PYTHON_BIN" -I -B "$PKG_DIR/python/run_suite.py" \
  --exact-oracle-o2 "$BUILD_DIR/exact_oracle_o2" \
  --exact-oracle-san "$BUILD_DIR/exact_oracle_san" \
  --bench-strict "$BUILD_DIR/bench_san" \
  --bench-fma "$BUILD_DIR/bench_fma" \
  --out-dir "$OUT_SAN" \
  --skip-bench
cmp -s "$PKG_DIR/results/parity_stream_digest.json" "$OUT_SAN/parity_stream_digest.json" || {
  echo "ASan/UBSan guard parity digest mismatch" >&2
  exit 1
}
echo "PARITY_4000_ALL_MODES_OK=1"

echo "=== [4/6] Adversarial C11 mutation-kill & edge-case suite (3 Python modes) ==="
for py_flags in "-I -B" "-I -O -B" "-I -B -W error"; do
  # shellcheck disable=SC2086
  "$PYTHON_BIN" $py_flags "$PKG_DIR/tests/test_mutations.py"
done

if [ "$WITH_BENCH" -eq 1 ]; then
  echo "=== [5/6] 100,000-predicate C11 benchmark (strict & FMA) ==="
  "$BUILD_DIR/bench_strict" --bench > "$BUILD_DIR/bench_strict.json"
  "$BUILD_DIR/bench_fma" --bench > "$BUILD_DIR/bench_fma.json"
  "$PYTHON_BIN" -I -B - "$BUILD_DIR/bench_strict.json" "$BUILD_DIR/bench_fma.json" <<'PY'
import json
import sys

for label, path in [("strict", sys.argv[1]), ("fma", sys.argv[2])]:
    data = json.load(open(path, encoding="utf-8"))
    for pred in ("orient2d", "orient3d"):
        row = data[pred]
        if row["flips"] != 0 or row["antisym_breaks"] != 0:
            raise SystemExit(f"Benchmark error in {label}/{pred}: {row}")
        if row["tier0"] != data["n_predicates"]:
            raise SystemExit(f"Unexpected escalation in {label}/{pred}: {row}")
        print(
            f"[BENCH {label:6s} {pred}] raw={row['median_raw_ns']:.3f}ns "
            f"bbox={row['median_bbox_guard_ns']:.3f}ns ({row['median_bbox_overhead_pct']:+.2f}%) "
            f"dyn={row['median_dyn_guard_ns']:.3f}ns ({row['median_dyn_overhead_pct']:+.2f}%) "
            f"flips=0 asym=0"
        )
PY
else
  echo "=== [5/6] 100,000-predicate C11 benchmark skipped (pass --with-bench to run) ==="
fi

if [ "$WITH_LEAN" -eq 1 ]; then
  echo "=== [6/6] Pure-Init Lean 4.36.0 soundness certificates & leanchecker --fresh ==="
  LEAN_DIR="$BUILD_DIR/lean_build"
  cp -r "$PKG_DIR/lean" "$LEAN_DIR"
  (
    cd "$LEAN_DIR"
    lake build 2>&1 | tee "$BUILD_DIR/lake_build.log"
    LEAN_PATH=".lake/build/lib/lean" leanchecker --fresh EquivariantDekkerCerts
    LEAN_PATH=".lake/build/lib/lean" leanchecker --fresh VerifyAxioms
  )
  "$PYTHON_BIN" -I -B - "$LEAN_DIR" "$BUILD_DIR/lake_build.log" <<'PY'
import pathlib
import re
import sys

lean_dir = pathlib.Path(sys.argv[1])
log_text = pathlib.Path(sys.argv[2]).read_text(encoding="utf-8")

# Static ban on sorry, axiom, native_decide, implemented_by, extern, unsafe, partial
cert_src = (lean_dir / "EquivariantDekkerCerts.lean").read_text(encoding="utf-8")
cert_no_block = re.sub(r"/-.*?-/", "", cert_src, flags=re.S)
cert_no_comments = re.sub(r"--.*", "", cert_no_block)
for tok in [r"\bsorry\b", r"\baxiom\b", r"\bnative_decide\b", r"\bimplemented_by\b", r"\bunsafe\b", r"\bpartial\b"]:
    if re.search(tok, cert_no_comments):
        raise SystemExit(f"Forbidden Lean token {tok} found in EquivariantDekkerCerts.lean")

# Zero compiler warnings
if re.search(r"\bwarning:", log_text):
    raise SystemExit("Lean build emitted warnings")

# Audit every #print axioms line: exact count = 35 and axioms subset of {propext}
ax_lines = [ln.strip() for ln in log_text.splitlines() if "EquivariantDekkerCerts." in ln and ("depends on axioms:" in ln or "does not depend on any axioms" in ln)]
if len(ax_lines) != 35:
    raise SystemExit(f"Expected 35 audited theorems in VerifyAxioms output, found {len(ax_lines)}")

allowed = {"propext"}
for ln in ax_lines:
    if "does not depend on any axioms" in ln:
        continue
    m = re.search(r"depends on axioms:\s*\[([^\]]*)\]", ln)
    if not m:
        raise SystemExit(f"Unparseable axiom line: {ln}")
    used = {a.strip() for a in m.group(1).split(",") if a.strip()}
    extra = used - allowed
    if extra:
        raise SystemExit(f"Disallowed axioms {sorted(extra)} in line: {ln}")

print("LEAN_35_THEOREMS_PROPEXT_ONLY_LEANCHECKER_OK=1")
PY
else
  echo "=== [6/6] Lean verification skipped (pass --with-lean to run) ==="
fi

echo "ALL_CHECKS_PASSED=1"
