"""Compare every native result field with rational arithmetic and stored layouts."""

import hashlib
import json
import subprocess
from fractions import Fraction as Q
from math import ceil, comb, floor
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BINARY = ROOT / "native" / "build" / "check"
SCALE = 4096
CASES = 4099


def records(domain):
    rows = json.loads((ROOT / "data" / f"{domain}.json").read_bytes())
    return [r["data"] for r in rows]


def oracle(row):
    mask, dose, threshold = row[:9], row[9], row[10]
    pupil, lag = row[11:16], row[16]
    wave, aperture, cd, focus = row[17:21]
    neighbours, colours = row[21:29], row[29]
    intensity = sum(Q(v, SCALE) * comb(2, i//3) * comb(2, i%3)
                    for i, v in enumerate(mask)) / 16
    printed = intensity * Q(dose, SCALE) >= Q(threshold, SCALE)
    products = [x*y for x, y in zip(pupil, pupil[lag:])]
    energy = sum(x*x for x in pupil)
    na = Q(aperture, 100)
    resolution = Q(wave, 10) / (4*na)
    depth = Q(wave, 10) / (2*na**2)
    passes = resolution <= Q(cd, 10) and depth >= Q(focus, 10)
    legal = all(((colours >> u) & 1) != ((colours >> v) & 1)
                for u, bits in enumerate(neighbours) for v in range(8) if bits >> v & 1)
    return (intensity*16*SCALE, int(printed), sum(products), energy, int(passes), int(legal))


def run(rows):
    stream = "".join(" ".join(map(str, row)) + "\n" for row in rows)
    result = subprocess.run([BINARY, "--stream"], input=stream, text=True,
                            stdout=subprocess.PIPE, check=True)
    answers = []
    for i, (row, line) in enumerate(zip(rows, result.stdout.splitlines(), strict=True)):
        answer = tuple(map(int, line.split()))
        if answer != oracle(row):
            raise ValueError(f"native disagreement at stream row {i}")
        answers.append(answer)
    return answers


def experiments():
    # The digest provides deterministic integer test data independent of the C corpus.
    settings = [s for s in records("optics")[0]["settings"] if s["k1"] == "1/4"]
    for i in range(CASES):
        raw = hashlib.shake_256(i.to_bytes(4, "big")).digest(42)
        samples = [int.from_bytes(raw[j:j+2], "big") % (SCALE+1) for j in range(0, 32, 2)]
        samples[9] = max(1, samples[9])
        colours = raw[32]
        graph = [0]*8
        for u in range(8):
            for v in range(u):
                if (raw[33+u] >> v & 1) and (i % 2 or (colours >> u ^ colours >> v) & 1):
                    graph[u] |= 1 << v
                    graph[v] |= 1 << u
        s = settings[i % len(settings)]
        wave = int(Q(s["wavelength_nm"])*10)
        aperture = int(Q(s["na"])*100)
        # The four quadrants immediately around the two process boundaries.
        cd = ceil(10*Q(s["half_pitch_nm"])) - i % 2
        focus = floor(10*Q(s["dof_nm"])) + (i//2) % 2
        yield [*samples, i % 6, wave, aperture, cd, focus, *graph, colours]


def layout_trials(base):
    _, lele, _, three, five = records("patterns")
    layouts = [lele["grating"], three["whole"], three["stitched"],
               five["whole"], five["stitched"]]
    total = 0
    for layout in layouts:
        n = len(layout["rectangles"])
        graph = [0]*8
        for u, v in layout["edges"]:
            graph[u] |= 1 << v
            graph[v] |= 1 << u
        answers = run([base[:21] + graph + [c] for c in range(1 << n)])
        valid = {i for i, answer in enumerate(answers) if answer[-1]}
        expected = set()
        if "colours" in layout["witness"]:
            assignment = sum(bit << i for i, bit in enumerate(layout["witness"]["colours"]))
            expected = {assignment, assignment ^ ((1 << n) - 1)}
        if valid != expected:
            raise ValueError("native colouring set disagrees with layout witness")
        total += len(answers)
    return total


def check_image(base, case, name):
    sample = case[name]
    profile = isinstance(sample["mask"], str)
    mask = [sample["mask"]] if profile else sample["mask"]
    h, w = len(mask), len(mask[0])

    def clear(x, y):
        if name == "dense":
            x %= 4
        if profile:
            y = 0
        return SCALE if 0 <= x < w and 0 <= y < h and mask[y][x] == "#" else 0

    def patch(get, x, y):
        return [get(x+dx, y+dy) for dy in (-1, 0, 1) for dx in (-1, 0, 1)]

    # Two passes of (1,2,1) convolve to (1,4,6,4,1) on each axis.
    halo = [(x, y) for y in range(-1, h+1) for x in range(-1, w+1)]
    first = run([patch(clear, x, y) + base[9:] for x, y in halo])
    if any(a[0] % 16 for a in first):
        raise ValueError("intermediate value cannot be scaled exactly")
    middle = {p: a[0]//16 for p, a in zip(halo, first)}
    sites = [(x, y) for y in range(h) for x in range(w)]
    # Every final intensity belongs to the 1/4096 grid. A unit dose and
    # ceil(4096*T/D) therefore give the same decision even at the binary32 tie.
    limit = ceil(SCALE * Q(case["threshold"]) / Q(case["dose"]))
    rows = [patch(lambda u, v: middle[u, v], x, y) + [SCALE, limit] + base[11:]
            for x, y in sites]
    for (x, y), answer in zip(sites, run(rows), strict=True):
        nums = sample["numerators"] if profile else sample["numerators"][y]
        line = sample["contour"] if profile else sample["contour"][y]
        intensity = Q(answer[0], 16*SCALE)
        if intensity != Q(nums[x], case["denominator"]) or answer[1] != int(line[x] == "#"):
            raise ValueError(f"native disagreement with {name} at ({x},{y})")
    return len(sites)


def check_reader():
    # Exercise a complete block and a final, unterminated row.
    example = " ".join(map(str, [4096]*16 + [4, 2000, 100, 500, 1000, 2, 1] + [0]*6 + [1]))
    answer = "65536 1 16777216 83886080 1 1\n"
    result = subprocess.run([BINARY, "--stream"], input=(example + "\n")*8208 + example,
                            text=True, stdout=subprocess.PIPE, check=True)
    if result.stdout != answer*8209:
        raise ValueError("stream block boundary")
    fields = example.split()
    invalid = ["", example + " 0", example + "\0", " ".join(fields[:-1]), "9"*512]
    for index, value in ((0, -1), (1, 4097), (9, 0), (16, 6), (17, 0), (18, 151),
                         (19, 20001), (21, 256), (29, 1 << 80)):
        invalid.append(" ".join(fields[:index] + [str(value)] + fields[index+1:]))
    invalid.append(" ".join(fields[:11] + ["0"]*5 + fields[16:]))
    for line in invalid:
        result = subprocess.run([BINARY, "--stream"], input=line, text=True, capture_output=True)
        if (result.returncode != 1 or result.stdout
                or result.stderr != "Invalid input or failed stream verification.\n"):
            raise ValueError("invalid stream input did not give the expected error")


def main():
    check_reader()
    rows = list(experiments())
    answers = run(rows)
    for col in (1, 4, 5):
        if {answer[col] for answer in answers} != {0, 1}:
            raise ValueError("a decision is missing one outcome")
    assignments = layout_trials(rows[0])
    bar, lines, tie = records("imaging")
    contours = sum(check_image(rows[0], case, key) for case, keys in
                   ((bar, ("before", "after")), (lines, ("isolated", "dense", "biased")),
                    (tie, ("profile",))) for key in keys)
    print(f"Exact stream agreement on {len(rows)} process cases, {assignments} colourings "
          f"and {contours} two-pass contour sites")


if __name__ == "__main__":
    main()
