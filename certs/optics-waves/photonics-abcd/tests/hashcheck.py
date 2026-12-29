"""Exercise SHA-256 through the padding boundary and partial updates."""
import hashlib
import subprocess


def reference():
    data = (bytes(range(256)) * 3907)[:1_000_000]
    batch = [hashlib.sha256(data[:n]).hexdigest() for n in range(258)]
    batch.append(hashlib.sha256(data).hexdigest())
    # The same messages are streamed with fourteen different chunk sizes.
    return batch * 14 + [hashlib.sha256(x).hexdigest() for x in (b"abc", b"a" * 1_000_000)]


def main():
    expected = reference()
    for binary in ("build/hash-test", "build/hash-test-san"):
        result = subprocess.run([binary], capture_output=True, text=True, check=True)
        if result.stderr or result.stdout.splitlines() != expected:
            raise ValueError(f"{binary} SHA-256 comparison failed {result.stderr}")
        limit = subprocess.run([binary, "overflow"], capture_output=True, text=True)
        if limit.returncode != 1 or limit.stderr != "rejected: SHA-256 length overflow\n":
            raise ValueError(f"{binary} SHA-256 overflow check failed {limit.stderr}")
        print(f"{binary} matched {len(expected)} digests and rejected length overflow")


if __name__ == "__main__":
    main()
