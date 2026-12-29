# Native integer verifier

`make native-check` builds and tests the scalar kernel plus every available SIMD
kernel. The x86 build probes CPU and OS support at runtime. AVX2 handles four
64-bit lanes per iteration, AVX-512F handles eight, and scalar code handles
tails. Other architectures use scalar code. The build disables automatic
vectorization and uses function-specific ISA targets.

## Stream format

`build/verify --stream` accepts one record per line, at most 255 bytes excluding
the newline. Use the letter shown and seven space-separated decimal integers.
Output is one line of unreduced integers per record. A malformed or out-of-range
line causes a nonzero exit. Earlier batches may already have been written.

| Input | Output |
| --- | --- |
| `L l c r A D K H` | `D*(2*c-l-r)+A*c`, `sign(2*K-H)` |
| `J p q s t a b ib` | `a*S1`, `D1`, `a*S1*D2+b*S2*D1`, `D1*D2`, `P`, `sign(abs(ib)-a)` |

For `L`, the three field values share a scale. Use `A/D` for the stencil
coefficient and `K/H` for κ². The GL codes −1, 0, +1 denote Type I, boundary
and Type II. For `J`, the two critical currents `a,b` and bias `ib` share a
scale. The bias classification concerns the first junction. Codes −1, 0, +1
denote subcritical, critical and overcritical.

For phase one take `(S1,C1,D1) = (2pq,q²−p²,p²+q²)`. Substitute `s,t`
for `p,q` for phase two. The phase coordinates are `(C/D,S/D)`.
The first two output pairs encode the first junction and total currents.
The fifth output divided by the fourth is the squared peak current at fixed
phase difference, with

```text
P = (a²+b²) D1 D2 + 2ab (C1 C2 + S1 S2).
```

The independent reference uses first differences for the stencil and computes
the same peak numerator as `(a−b)²(pt−qs)² + (a+b)²(ps+qt)²`. This follows
by expanding the two squares. Each stream batch is checked against that
reference before printing.

## Arithmetic bounds

* The fields have magnitude at most 400,000,000. Each of `A,D,K,H` is positive
  and at most 10⁹, except `A` may be zero. Curvature has magnitude at most
  1.6 × 10⁹ and the cleared residual at most 2 × 10¹⁸.
* Each phase pair must be nonzero, with coordinates of magnitude at most 100
  and `q,t` nonnegative. A zero denominator represents the point (−1, 0).
  Both critical currents are positive. All current magnitudes are at most
  20,000. Each `D` is at most 20,000. The dot product has magnitude at most
  `D1 D2 ≤ 4 × 10⁸` by the unit-circle identity. The total current numerator
  has magnitude at most 1.6 × 10¹³, and `P ≤ (a+b)² D1 D2 ≤ 6.4 × 10¹⁷`.

These bounds keep each vector **multiplicand** within signed 32 bits. Signed
widening multiplication takes the low 32 bits of each 64-bit lane and returns
the full 64-bit product. Sums, differences and comparisons use 64-bit lanes.
All scalar intermediates fit in signed 64 bits.

## Tests and timing

`--check` covers both kernels at lengths 0 through 17, 4095 and 4096.
It compares every output bit with the reference, checks untouched padding
and injects one input increment or one output bit flip at a time into every
column of 17-row batches. Malformed input rejections are counted separately.

`make bench` times kernels on a hot batch of 256 rows with a monotonic clock.
Each sample runs 16,384 calls. Speedup divides the scalar median by the
corresponding SIMD median over nine samples. Setup, input validation and
reference checks are outside the timer. Each timed sample is checked.

The [source mutation test](../tests/native_faults.sh) separately compiles two
faults per available implementation. Each mutant must fail on the expected
kernel and row. A compile error or an unrelated nonzero exit fails the test.
