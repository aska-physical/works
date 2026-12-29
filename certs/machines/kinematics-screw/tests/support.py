"""Small subprocess helpers for the Linux audit."""
from pathlib import Path
from resource import RUSAGE_CHILDREN, getrusage
import subprocess
import sys

DATA = "data/certificates.txt"
MODES = [[sys.executable, "-I", *opts, "-B", *warn]
         for warn in ([], ["-W", "error"]) for opts in ([], ["-O"])]
BUILDS = ("build/opt", "build/san")
BATCHES = {
    4096: "4cd9458e162ee56e9a400234c6519708a259ad4ffc9c01dad56b4b1577459f12",
    16384: "87b7dcff8b29c532190b389bcc182ae6bf30c5addc74cc95a90e39fbc75016a1",
    65536: "1b901f1d1bfefcbecc9b9f3e1d0052be47cb14298e8e389b0a762c10ded41ead",
}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def run(command, code=0, raw=None):
    result = subprocess.run(command, input=raw, capture_output=True, timeout=120)
    err = result.stderr.decode("utf-8", errors="replace")
    require(result.returncode == code and "Sanitizer" not in err and "runtime error:" not in err,
            f"unexpected exit {result.returncode} from {command}\n{err}")
    if code:
        require(not result.stdout and err, f"missing clean rejection from {command}")
    return result.stdout, err


def peak():
    # Linux ru_maxrss can include a previous program in this PID before exec.
    # VmHWM measures this process image. Child accounting includes compilers.
    status = Path("/proc/self/status").read_text().splitlines()
    own = next(int(line.split()[1]) for line in status if line.startswith("VmHWM:"))
    kib = max(own, getrusage(RUSAGE_CHILDREN).ru_maxrss)
    require(kib < 250*1024, f"RSS exceeds limit: {kib} KiB")
    print(f"peak_rss_kib={kib}")


def data():
    return Path(DATA).read_bytes()
