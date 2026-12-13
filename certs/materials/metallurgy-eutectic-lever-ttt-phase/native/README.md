# Integer verification kernels

Each row combines independent tests for a tie line, an increment of
solidification and a grain size. The test harness checks the input bounds
before calling any kernel. Compositions use parts per ten thousand by mass.
The following scales define the twenty signed output words in [engine.h](engine.h).

## Phase and constituent fractions

The endpoints and reacting parent obey `0 ≤ a < e < b ≤ 10000`. The charge
`x` can lie anywhere from 0 to 10000. The first two numerators share the
denominator `w = b − a`. The admissibility flag is one on the closed tie
line. Outside it the signed fractions expose the failed mixture assumption.

The primary and eutectic fractions have denominator `s = e − a` for
`x ≤ e` and `s = b − e` otherwise. After the eutectic splits, the two
product numerators have denominator `sw`. Each is the sum of at most two
products of differences, each bounded in magnitude by 100 million.

## Liquid enrichment

For an initial liquid composition `1 ≤ c ≤ 5000`, freeze a fraction
`r/100` of a unit parcel with partition coefficient `k/100`. The integers
satisfy `1 ≤ r ≤ 50` and `1 ≤ k ≤ 99`. The deposit has denominator 100.
Write `h = 10000 − kr` and `t = 100(100 − r)`. The next concentration
`c′ = ch/t` and its increase both have denominator `t`.

For a step ending at the eutectic, the matching equilibrium tie line runs
from `kc′/100` to `c′`. The equilibrium liquid fraction has numerator
`n = 100t − kh` and denominator `d = (100 − k)h`. The liquid excess has
numerator `(100 − r)d − 100n` and denominator `100d`. The bounds on `r`
and `k` imply `r(100 + k) < 10000`, so the equilibrium fraction is positive.
Both `n` and `d` are at most one million. Every product in the comparison
is at most 100 million.

## Grain size and strength

The grain diameter is `(p/q)²` micrometres with both integers in 1 to 1000.
The classical strength numerator `100p + 300q` has denominator `p`. Below
the crossover `10p < q`, the softening branch uses `100q + 30000p` over
`q`. Otherwise the classical value applies. Both branches are evaluated
before selection. Neither numerator exceeds 30.1 million.

A set wall flag proves that the classical extrapolation exceeds the
idealised shear limit in MPa, since six times the strength exceeds 26000
and π exceeds 3. A clear flag is inconclusive. The comparison uses products
no larger than 26 million. All four calculations fit signed 32-bit lanes.

## Checks and timing

The [rational oracle](fixtures.py) computes 8,197 rows, including both sides
of each phase boundary. The three translations of [the kernel](kernel.inc)
process one, eight or sixteen rows per iteration. A scalar loop handles
remainders. Additional calls at offset three cover lengths zero to 31.
The harness checks untouched words, including padding, against a sentinel.

Each build also compiles eight separate [arithmetic mutations](mutations.py)
per translation. A mutation counts as killed only when it changes a result
relative to the oracle. A build failure or a crash fails the suite.

Each of seven trials rotates the order of the three paths and measures
process CPU time for 1,024 calls on the full batch. The harness checks
the final output after each timed interval. Reported speedups divide
the scalar median by the median for each path.
