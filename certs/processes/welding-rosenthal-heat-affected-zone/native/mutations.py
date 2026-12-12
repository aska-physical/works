"""Compile one source edit at a time and require the designated path to fail."""

from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory


SCALAR_EDITS = (
    ("rise > net", "rise >= net"),
    ("net < time_den", "net <= time_den"),
    ("net > time_den", "net >= time_den"),
    ("1000000u < volume", "1000000u <= volume"),
    ("< hatch", "<= hatch"),
    ("< layer", "<= layer"),
    ("laser > limit", "laser >= limit"),
    ("c.q *", "(c.q - 1u) *"),
    ("c.n *", "(c.n + (c.n == 103993u)) *"),
    ("c.n *", "(c.n + (c.n == 104348u)) *"),
    ("rise * rise", "rise"),
    ("800u - preheat", "801u - preheat"),
)

VECTOR_EDITS = (
    ("column(RATE_LIMIT)", "sub(column(RATE_LIMIT), splat(1))"),
    ("column(TIME_LOW)", "column(TIME_HIGH)"),
    ("column(TIME_HIGH)", "column(TIME_LOW)"),
    ("splat(1000000)", "splat(999999)"),
    ("gt32(hatch, column(WIDTH))", "gt32(column(WIDTH), hatch)"),
    ("gt32(layer, column(DEPTH))", "gt32(column(DEPTH), layer)"),
    ("mul(limit, limit)", "limit"),
    ("splat((int)c.n)", "splat((int)c.n + 1)"),
    ("splat((int)c.n)", "splat((int)c.n + (c.n == 103993u))"),
    ("splat((int)c.n)", "splat((int)c.n + (c.n == 104348u))"),
    ("interleave(even_mask, odd_mask)", "interleave(odd_mask, even_mask)"),
    ("scalar(b, c, i, end, out);", ""),
)

PATHS = (
    ("scalar", "scalar", "scalar.c", SCALAR_EDITS),
    ("avx2", "AVX2", "vector.c", VECTOR_EDITS),
    ("avx512f", "AVX-512F", "vector.c", VECTOR_EDITS),
)


def test_parser(fixture):
    first, rest = fixture.split(b'\n', 1)
    invalid = [fixture[:-1], fixture + b'0\n', rest, b'\n' + fixture,
               first + b' 0\n' + rest, first + b'\x00\n' + rest]
    for index, value in ((0, b'-1'), (0, b'4294967297'), (1, b'0'),
                         (4, b'500'), (5, first.split()[4]), (7, b'1201'), (8, b'0'),
                         (11, b'401'), (16, b'1001'), (17, b'128'), (18, b'128')):
        row = first.split()
        row[index] = value
        invalid.append(b' '.join(row) + b'\n' + rest)
    reversed_times = first.split()
    reversed_times[7:9] = [b'2', b'1']
    invalid.append(b' '.join(reversed_times) + b'\n' + rest)
    for index, data in enumerate(invalid):
        run = subprocess.run(['build/run'], input=data, capture_output=True)
        if run.returncode != 2 or run.stderr != b'invalid schedule fixture\n':
            raise RuntimeError(f'parser case {index} failed, output {run.stderr!r}')
    print(f'{len(invalid)} malformed schedule fixtures rejected')


def check_edits(directory, compiler, flags, fixture):
    mutant = directory / 'mutant.c'
    program = directory / 'check'
    killed = 0
    for (name, label, filename, edits), options in zip(PATHS, flags, strict=True):
        objects = ['build/driver.o'] + [
            f'build/{other}.o' for other, *_ in PATHS if other != name
        ]
        source = Path(filename).read_text(encoding='ascii')
        for old, new in edits:
            if source.count(old) != 1:
                raise ValueError(f'ambiguous or missing source fragment {old!r}')
            mutant.write_text(source.replace(old, new), encoding='ascii')
            subprocess.run([*compiler, *options, '-I.', mutant, *objects, '-o', program],
                           check=True)
            run = subprocess.run([program], input=fixture, capture_output=True)
            marker = f'mismatch {label} row '.encode('ascii')
            if run.returncode != 1 or not run.stderr.startswith(marker):
                raise RuntimeError(f'{label} mutation {old!r} to {new!r} failed, '
                                   f'output {run.stdout!r} {run.stderr!r}')
            killed += 1
    total = sum(len(edits) for *_, edits in PATHS)
    print(f'native source mutations killed {killed}/{total} (100%)')


if __name__ == '__main__':
    cc, strict, *isa = map(shlex.split, sys.argv[1:])
    data = Path('build/schedules.txt').read_bytes()
    test_parser(data)
    with TemporaryDirectory(dir='build') as temp:
        check_edits(Path(temp), cc + strict, isa, data)
