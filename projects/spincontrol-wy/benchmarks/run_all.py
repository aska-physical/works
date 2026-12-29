"""Run the benchmarks.

    python benchmarks/run_all.py                 all benchmarks, writes results/
    python benchmarks/run_all.py mri gates       only these
    python benchmarks/run_all.py --check mri     recompute and compare with results/ byte by byte
    python benchmarks/run_all.py timing          wall-clock table (never part of --check)

``sensing`` uses a pulse designed by ``gates``.  Results are reproducible byte for byte on one
machine; across machines the optimiser may follow slightly different paths.
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import RESULTS, dump, load_pulse, pack


def produce(name):
    if name == "timing":
        import timing
        return {"timing.json": dump(timing.run(), 3)}
    if name == "mri":
        import mri
        result, pulses = mri.run()
    elif name == "gates":
        import gates
        result, pulses = gates.run()
    else:
        import sensing
        result, taper = sensing.run(load_pulse("gates", "gate_X_exact_7pi_N64"))
        return {"sensing.json": dump(result), "sensing_positions.json": dump(taper, 17)}
    return {f"{name}.json": dump(result), f"{name}_pulses.json": dump(pack(pulses), 17)}


def main(arguments):
    check = "--check" in arguments
    names = [a for a in arguments if a != "--check"] or ["mri", "gates", "sensing"] + ["timing"] * (not check)
    unknown = set(names) - {"mri", "gates", "sensing", "timing"}
    if unknown or (check and "timing" in names):
        print(__doc__)
        return 2
    RESULTS.mkdir(exist_ok=True)
    failed = False
    for name in names:
        begin = time.perf_counter()
        for file, text in produce(name).items():
            path = RESULTS / file
            if check:
                same = path.exists() and path.read_text() == text
                failed |= not same
                print(f"{file}: {'identical' if same else 'DIFFERENT'}")
            else:
                path.write_text(text)
                print(f"wrote results/{file}")
        print(f"{name}: {time.perf_counter() - begin:.0f} s", flush=True)
    return int(failed)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
