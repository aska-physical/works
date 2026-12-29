"""Finite fault campaign. Count only failures with the intended diagnostic."""

from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile


# A replacement must hit one site, compile successfully and fail at run time.
PYTHON = [
    ("16*a - 4*d", "16*a + 4*d"),
    ("1077136747, 33398", "1077136746, 33398"),
    ("absorbed * power)**2", "absorbed * power)**3"),
    ("diffusivity * speed * radius**3", "diffusivity * speed * radius**2"),
    ("heat / ratio**2", "heat / ratio"),
    ("Q(power, 100*u)", "Q(power, 10*u)"),
    ("score > 1", "score >= 1"),
    ("(w*d)**2 - (h*d)**2", "(w*d)**2 + (h*d)**2"),
    ("above(Q(length, w)", "above(Q(w, length)"),
    ("feasible=not defects", "feasible=bool(defects)"),
    ("Q(d, 10**6)**2", "Q(d, 10**6)"),
    ("depth_width=Q(d, w)", "depth_width=Q(w, d)"),
    ("pmax = isqrt(", "pmax = 1 + isqrt("),
    ("halfway and significand % 2", "halfway and not significand % 2"),
    ('rounded("xx+yy", xx+yy)', 'rounded("xx+yy", xx+xx)'),
    ("decision = key + 2*lack", "decision = key + 4*lack"),
    ("alpha*tm > d*d", "alpha*tm >= d*d"),
    ("(d**2 - t**2) * w**2", "(d**2 + t**2) * w**2"),
]

# Corrupt a claim, then recompute the digest of the modified bytes in the scratch manifest.
CERTIFICATES = [
    ("bounds", ("minimum_interior_denominator",), 218),
    ("window", ("cases", "contact", "feasible"), False),
    ("window", ("cases", "keyhole", "energy_J_mm3"), "499/9"),
    ("window", ("cases", "lack", "grid", "h"), 134),
    ("window", ("cases", "all_three", "mask"), 8),
    ("window", ("maxima", "l"), 472),
    ("properties", ("samples", "IN718", "cooling_K_s"), "0"),
    ("properties", ("scaling_from_sound", "radius", "squared_ratio"), "1/9"),
    ("binary32", ("trace", 4, "bits"), "3f800000"),
    ("batch", ("sha256",), "0"*64),
]

NATIVE = [
    ("(ap * ap) * UINT64_C", "(ap + ap) * UINT64_C"),
    ("transport * 33398u", "transport * 33397u"),
    ("transport * 33398u", "transport * 33399u"),
    ("tw * tw > wd * wd", "tw * tw >= wd * wd"),
    ("113u >= w * 355u", "113u > w * 355u"),
    ("2u * d > w", "2u * d >= w"),
    ("300u) > d * d", "300u) >= d * d"),
    ("defects == 0 ?", "defects != 0 ?"),
    ("for (; n - i >= 8;", "n -= n % 8; for (; n - i >= 8;"),
    ("_mm256_set1_epi32(33398)", "_mm256_set1_epi32(33397)"),
    ("_mm256_set1_epi32(33398)", "_mm256_set1_epi32(33399)"),
    ("_mm256_blend_epi32(even, odd, 0xaa)", "_mm256_blend_epi32(even, odd, 0x55)"),
    ("_mm256_set1_epi32(INT32_MIN)", "_mm256_set1_epi32(0)"),
    ("_mm256_set1_epi32(113)", "_mm256_set1_epi32(112)"),
    ("_mm256_add_epi32(d, d)", "_mm256_add_epi32(w, d)"),
    ("_mm256_set1_epi32(300)", "_mm256_set1_epi32(301)"),
    ("for (; n - i >= 16;", "n -= n % 16; for (; n - i >= 16;"),
    ("_mm512_set1_epi32(33398)", "_mm512_set1_epi32(33397)"),
    ("_mm512_set1_epi32(33398)", "_mm512_set1_epi32(33399)"),
    ("INT64_C(1) << 32", "INT64_C(1) << 31"),
    ("_mm512_cmpgt_epu32_mask(", "_mm512_cmpgt_epi32_mask("),
    ("_mm512_cmpge_epi32_mask(", "_mm512_cmpgt_epi32_mask("),
    ("_mm512_add_epi32(d, d)", "_mm512_add_epi32(w, d)"),
    ("_mm512_set1_epi32(300)", "_mm512_set1_epi32(301)"),
]


def change(source, pair):
    old, new = pair
    if old == new or source.count(old) != 1:
        raise RuntimeError("missing or ambiguous mutation site " + old)
    return source.replace(old, new)


def check_rejection(directory, diagnostic=b"ValueError:"):
    result = subprocess.run([sys.executable, "-I", "-O", "-B", "oracle.py"],
                            cwd=directory, capture_output=True, timeout=60)
    if result.returncode != 1 or diagnostic not in result.stderr:
        raise RuntimeError(("surviving or broken mutation", diagnostic, result))


def python_tests(directory):
    src = Path("oracle.py").read_text(encoding="utf-8")
    target = directory / "oracle.py"
    shutil.copytree("certificates", directory / "certificates")
    shutil.copy("SHA256SUMS", directory)
    for pair in PYTHON:
        edited = change(src, pair)
        compile(edited, "oracle.py", "exec")
        target.write_text(edited, encoding="utf-8")
        check_rejection(directory)
    print(f"Python source killed {len(PYTHON)}/{len(PYTHON)}")
    target.write_text(src, encoding="utf-8")
    manifest = Path("SHA256SUMS").read_text(encoding="ascii")
    for name, keys, replacement in CERTIFICATES:
        path = Path("certificates", name + ".json")
        old = path.read_bytes()
        data = json.loads(old)
        node = data
        for key in keys[:-1]:
            node = node[key]
        if node[keys[-1]] == replacement:
            raise RuntimeError("unchanged claim " + name)
        node[keys[-1]] = replacement
        # Preserve the certificate's existing key order, including numeric masks.
        new = (json.dumps(data, indent=2) + "\n").encode()
        (directory / path).write_bytes(new)
        revised = change(manifest, (hashlib.sha256(old).hexdigest(),
                                    hashlib.sha256(new).hexdigest()))
        (directory / "SHA256SUMS").write_text(revised, encoding="ascii")
        check_rejection(directory, b"ValueError: different bytes in " + bytes(path))
        (directory / path).write_bytes(old)
    (directory / "SHA256SUMS").write_text(manifest[1:], encoding="ascii")
    check_rejection(directory, b"ValueError: different bytes in SHA256SUMS")
    count = len(CERTIFICATES) + 1
    print(f"Certificates and manifest killed {count}/{count}")


def native_tests(directory, compiler, flags, label):
    command = shlex.split(compiler) + shlex.split(flags) + ["-Inative"]
    driver = directory / "driver.o"
    subprocess.run([*command, "-c", "native/main.c", "-o", driver], check=True)
    source = Path("native/kernels.c").read_text(encoding="utf-8")

    def build_and_test(index):
        pair = NATIVE[index]
        executable = directory / f"mutant{index}"
        edited = executable.with_suffix(".c")
        edited.write_text(change(source, pair), encoding="utf-8")
        subprocess.run([*command, edited, driver, "-o", executable], check=True)
        result = subprocess.run([executable, "build/batch.bin"], capture_output=True, timeout=60)
        if (result.returncode != 1 or b"mismatch at row" not in result.stderr
                or b"differing bits" not in result.stderr or b"Sanitizer" in result.stderr
                or b"runtime error" in result.stderr):
            raise RuntimeError(("surviving or broken native mutation", pair, result))

    # Only compilation and negative tests run concurrently. Timing is separate.
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(build_and_test, range(len(NATIVE))))
    print(f"Native {label} killed {len(NATIVE)}/{len(NATIVE)}")


def main(compiler, optimised, sanitised):
    for binary in ("build/verify", "build/sanitised"):
        subprocess.run([binary, "build/batch.bin"], check=True, stdout=subprocess.PIPE)
    with tempfile.TemporaryDirectory(dir="build") as folder:
        directory = Path(folder)
        python_tests(directory)
        native_tests(directory, compiler, optimised, "optimised")
        native_tests(directory, compiler, sanitised, "sanitised")
    print("100% of injected mutations killed")


if __name__ == "__main__":
    main(*sys.argv[1:])
