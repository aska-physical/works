"""Inject one source change at a time and demand an independent rejection."""

from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import quartz
import verify


# A mutant must run to completion and emit certificates. A build error or
# exception inside the mutated generator is a harness failure, never a kill.
MUTATIONS = {
    "bvd.py": (
        ("1 / (self.Lm * self.Cm)", "2 / (self.Lm * self.Cm)"),
        ("1 + self.Cm / self.C0", "1 + 2 * self.Cm / self.C0"),
        ("self.Cm / (self.C0 + self.Cm)", "self.Cm / self.C0"),
        ("(self.C0 * self.Rm) ** 2", "((self.C0 + self.Cm) * self.Rm) ** 2"),
        ("self.C0 + load", "self.C0 + 2 * load"),
        ("s * self.Lm * c - 1", "s * self.Lm * c + 1"),
        ("s * (r * c) ** 2", "s * (r * c) ** 2 * 2"),
        ("x * x + loss", "x * x + 2 * loss"),
        ("(c - p * x) ** 2", "(c + p * x) ** 2"),
        ("c * x - p * D", "c * x + p * D"),
        ("s * r * c * c / D", "s * r * c / D"),
        ("-B / D", "B / D"),
        ("r * c * c / H", "r * c / H"),
        ("B / H", "-B / H"),
        ("if D else None", "if D else (0, 0)"),
        ("if H else None", "if H else (0, 0)"),
        ("self.impedance[1] > 0", "self.impedance[1] >= 0"),
        ("b = self.Cm / self.C0 - h", "b = abs(self.Cm / self.C0 - h)"),
        ("b * b <= 4 * h", "b * b < 4 * h"),
        ("1 + b / 2", "1 + b / 3"),
        ("k2 < 1", "k2 <= 1"),
        ("rational(d) ** 2", "rational(d)"),
    ),
    "laws.py": (
        ("c * (2 * p + c), 1", "c * (2 * p + 2 * c), 1"),
        ("(2 * x - a)**2", "(2 * x + a)**2"),
        ("b**2 - 4 * h - (2 * x", "b**2 - 3 * h - (2 * x"),
        ("(q * T + d * E)**2", "(q * T - d * E)**2"),
    ),
    "quartz.py": (
        ("2 * rem > b", "2 * rem > 2 * b"),
        ("-b / (g**2 + b**2)", "b / (g**2 + b**2)"),
    ),
}


def source_test(folder):
    for name in ("generate.py", "examples.py", *MUTATIONS):
        shutil.copyfile(ROOT / name, folder / name)
    data = folder / "data"

    def generate():
        subprocess.run([sys.executable, "-I", "-B", "-W", "error",
                        str(folder / "generate.py"), str(data)], check=True)

    generate()
    verify.verify(data)
    count = 0
    for name, changes in MUTATIONS.items():
        source = (ROOT / name).read_text(encoding="utf-8")
        for before, after in changes:
            if source.count(before) != 1:
                raise ValueError(f"ambiguous mutation in {name} at {before}")
            (folder / name).write_text(source.replace(before, after), encoding="utf-8")
            generate()
            try:
                verify.verify(data)
            except ValueError:
                count += 1
            else:
                raise ValueError(f"surviving mutation in {name} at {before}")
        (folder / name).write_text(source, encoding="utf-8")
    return count


def transcript_test():
    record = verify.read(ROOT / "data" / "counterexamples.json")["quartz"]
    quartz.verify(record)
    count = 0
    words = record["binary32"]
    if len(words) != 23:
        raise ValueError("incomplete binary32 trace")
    for name, original in list(words.items()):
        for bit in range(32):
            words[name] = f"{int(original, 16) ^ (1 << bit):08x}"
            try:
                quartz.verify(record)
            except ValueError:
                count += 1
            else:
                raise ValueError(f"accepted changed bit {bit} of {name}")
        words[name] = original
    quartz.verify(record)
    return count, 32 * len(words)


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        killed = source_test(Path(directory))
    rejected, total = transcript_test()
    print(f"Python source mutations killed {killed}/{sum(map(len, MUTATIONS.values()))}, "
          f"quartz transcript bit flips rejected {rejected}/{total} (100%)")
