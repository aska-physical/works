# Running the checks

From the repository root, run

```sh
OMP_NUM_THREADS=1 make check
```

The full offline check needs Python 3.10 or later with its standard library,
GNU Make, `sha256sum`, and a C11 compiler supporting x86 target attributes,
intrinsics, AddressSanitizer and UndefinedBehaviorSanitizer. The processor
and operating system must support AVX2 and AVX-512F. The native verifier
checks both instruction sets before calling the vector kernels and fails
if either is unavailable.

| Target | What it does |
|---|---|
| `make proofs` | Rebuilds both tables and the SHA-256 manifest in memory, checks the bytes and verifies the mathematics |
| `make mutations` | Runs the Python fault tests and rejects invalid cycle inputs |
| `make sanitize` | Runs the C11 checks and all native mutations with both sanitisers enabled |
| `make native` | Runs the optimised native checks without timing |
| `make bench` | Runs the optimised native checks followed by CPU timing |
| `make regenerate` | Replaces the two data files and their manifest, then verifies the new files |
| `make clean` | Removes the two local executables |

The first two targets also work on systems without the vector instruction
sets. The full check runs them in order, then runs `sanitize` and `bench`.
The makefile sets the thread count to one.

## Exact calculations

To examine another design, start Python from the repository root and use
integers or fractions for the inputs.

```python
from fractions import Fraction as Q
from cycles import brayton, rankine

case = brayton(3, Q(25, 4), Q(4, 5), Q(4, 5), Q(1, 2))
print(case["net"], case["efficiency"], case["efficiency_regen"])
# 5/6 10/33 20/73

pump = rankine(Q(1, 1000), 12000, Q(4, 5), 1000)
print(pump["pump_work"], pump["rankine_bwr"])
# 15 3/200
```

The Brayton arguments are the isentropic temperature ratio, inlet temperature
ratio, compressor efficiency, turbine efficiency and regenerator effectiveness.
The last three default to unity. Efficiencies are returned only when the shaft
delivers work and the corresponding heat input is positive. The Rankine
arguments use m³/kg, kPa, dimensionless efficiency and kJ/kg respectively.

[Generation](generate.py) and [verification](verify.py) both run under
`-I -B`, `-I -O -B` and `-I -B -W error`. The same symbolic proofs run in
each mode. Verification uses the factored work and the heat rejected by the
cycle to check the direct component calculation. It checks the exact binary32
rounding intervals and derives every map output from rational temperatures
and specific energies. [SHA256SUMS](SHA256SUMS) covers both data files.

## Scaled-integer interface

Each line of [the map](data/maps.txt) contains four inputs followed by eight
outputs, all in signed decimal, with one space between fields. The native
interface uses disjoint arrays, one per column. With scale $S=64$, the first
four fields are $(x,y,a,b)=S(t,h,c,d)$. Require $65\leq x,y\leq512$ and
$1\leq a,b\leq64$. The [input reader](native/verify.c) enforces these bounds.

Define $U=aby$, $V=xS^2$, $N=(x-S)(U-V)$, $D=aV$ and
$H=xS[a(y-S)-S(x-S)]$. The [kernels](native/compute.inc) return the
following eight words without division.

| Positions after the inputs | Words | Interpretation |
|---|---|---|
| 1, 2 | $N,D$ | Net work $N/D$ |
| 3, 4 | $N,H$ | Thermal efficiency $N/H$ for $N,H>0$ |
| 5, 6 | $V,U$ | Back-work ratio $V/U$ |
| 7 | $\operatorname{sgn}(U-V)$ | Consuming, balanced or delivering shaft power |
| 8 | $\operatorname{sgn}(H-(x-S)U)$ | Sign of the exhaust temperature minus the compressor discharge temperature |

The pairs retain their common factors. The heat input is $H/D$, so a zero
denominator is diagnostic and must never be divided into the numerator.
A negative heat input lies outside the fired power cycle. The last sign
always describes temperature ordering. It describes an efficiency change
only for a power-producing cycle.

Both $U$ and $V$ are at most $2^{21}$, and $D\leq2^{27}$.
The absolute difference inside the brackets of $H$ is at most $64\cdot448$.
Hence $|H|$, $|N|$ and $(x-S)U$ are each at most $448\cdot2^{21}$.
Even the difference in the final sign test fits in a signed 32-bit word.
The finer binary32 witness has scale 512 and uses a separate signed 64-bit
calculation.

## Coverage and timing

The [design set](designs.py) includes 56 full sweeps of 448 ratios, all 16
box corners (two already in the sweeps), 39 triplets straddling work ceilings,
two triplets around irreversible regeneration crossovers and three cases
around $A=1$. The 25,228 unique rows include 31 shaft balances, 49 zero
heat inputs and seven exact temperature ties.

The scalar loop is compiled with `-fno-tree-vectorize`. The vector loops
use explicit intrinsics for eight and sixteen lanes. Each runs against the
rational reference and both other implementations. The test sums the set
bits of the wordwise exclusive OR. Prefix lengths 0 through 31 exercise
every remainder, with sentinel words beyond the requested length.

[Python mutations](mutations.py) change 18 cycle calculations, eight map
expressions and four symbolic identities. The verifier must also reject
339 separate changes to certificate fields, 352 binary32 bit flips and a
consistent but odd significand at a rounding tie. The native tests inject
eight faults per implementation, including an ideal crossover substituted
for an irreversible one. Only full vector blocks contribute to mutation
detection. A fault-free control must pass first.

Timing uses process CPU time. Each of seven trials per implementation
measures 1,024 sweeps, or 25,833,472 rows. The order rotates each trial.
Warm-up, file input, allocation, fault injection and checksum verification
are outside the timed region. The speed-up is the scalar median divided by
the corresponding vector median. Timings depend on the processor, compiler
and memory system.
