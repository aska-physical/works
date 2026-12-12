# Integer verification kernels

The native checks use a bounded subset of the rational laws. A row combines
separate contact, wear and life examples. It need not describe a single
physical bearing. The reduced modulus and radius are inputs here.

| Input | Integer range | Unit or interpretation |
|---|---:|---|
| F | 1–2,500 | normal force in N |
| E | 50,000–250,000 | reduced modulus in MPa |
| R | 2–500 | reduced radius in mm |
| ℓ | 1–200 | cylinder length in mm |
| A | 1–200 | nominal wear area in mm² |
| H | 100–10,000 | indentation hardness in MPa |
| s | 0–1,000,000 | sliding distance in mm |
| k | 0–10,000 | wear coefficient in parts per million |
| C, P | 1–80 each | dynamic rating and equivalent bearing load in kN |
| n | 0–49 | Poisson ratio n/100 |
| z | 0–150 | normalised depth t = z/50 |

Each field occupies a column of unsigned 64-bit words. The fixture contains
little-endian columns without padding. The harness spaces the columns in
memory so that their starts fall on different cache lines. The scalar loop
processes one row per step. The packed loops process four or eight, then pass
any remainder to the scalar loop.

## Exact outputs

The harness compares both parts of every fraction before cancellation.

| Quantity | Numerator | Denominator |
|---|---:|---:|
| Sphere a³ | 3FR | 4E |
| Sphere (πp₀)³ | 6FE² | R² |
| Line πb² | 4FR | ℓE |
| Line πp₀² | FE | ℓR |
| Wear volume | kFs | 10⁶ H |
| Wear depth | kFs | 10⁶ HA |
| Ball life | C³ | P³ |
| Cube of roller life | C¹⁰ | P¹⁰ |

Three more words give two bounds on the principal shear divided by peak
pressure, with a common denominator. Set Q = 2²⁰ and S = 2,500 + z².
For each endpoint T of the angle interval in units of 1/Q the fraction is

    [3 × 2,500 × 100 × 50Q − 2S(100 + n)(50Q − zT)] / [4S × 100 × 50Q].

The coefficient of T is non-negative. The fixture encloses atan(1/t)
between consecutive multiples of 1/Q, using π/2 at zero. It reduces the
argument by subtraction from π/2 or addition to π/4. Machin’s identity
π/4 = 4 atan(1/5) − atan(1/239) leaves all series arguments at most 1/2 in
magnitude. Two adjacent alternating sums enclose each arctangent. The
reference calculation forms the radial and axial stresses separately and
takes half their difference. It also derives both pressures from the
corresponding contact widths.

## Bounds and tests

The packed multiply takes the low 32 bits of each operand and returns the
full 64-bit product. The harness enforces the input ranges before dispatch.
The largest intermediate reused as a factor for pressure is 6FE ≤ 3,750,000,000.
For life it is 80⁵ = 3,276,800,000. For wear, kF ≤ 25,000,000 and
HA ≤ 2,000,000. For shear, 2S(100 + n) ≤ 7,450,000 and
4S × 100 × 50 ≤ 500,000,000. The harness checks that zT ≤ 50Q and
that the lower shear numerator is non-negative. Thus every multiplication
uses factors below 2³², including the last square for roller life.
The final products fit in 64 bits.

The test covers 8,203 distinct rows and all 6,400 rating and load pairs.
It checks unaligned ranges of length 0 to 16 and guards the unused words.
Ten altered equations run on each path. A mutation counts as detected only
when its intended output column differs from the reference in a complete
group of eight rows. The three mutated results must also match one another.

The benchmark rotates path order through seven trials after warming each
path. Each trial times 256 complete sweeps per path with the process CPU
clock. Fixture preparation and bit comparisons fall outside the timed
interval. The kernels are compiled separately with automatic vectorisation
and link-time optimisation disabled. Every trial ends with a comparison
against the reference. The clean target removes the fixture and binaries.
