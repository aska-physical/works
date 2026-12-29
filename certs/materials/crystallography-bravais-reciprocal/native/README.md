# Native checks

Run the following targets from the repository root.

| Command | Work |
| --- | --- |
| `make native` | Check a signed Miller grid, boundary cases, mutations and the JSONL corpus. |
| `make sanitize` | Repeat the native checks with address and undefined behavior sanitizers. |
| `make bench` | Time each kernel on every supported path. |

`dispatch` returns the scalar path followed by the available AVX2 and AVX-512F
paths. Runtime CPU feature checks guard the calls. The final entry is the
preferred path. The verifier exercises all returned paths, including their
scalar tails. The SIMD kernels process four or eight signed 64-bit lanes.
Only the target-specific functions use these instruction sets.

## Record and result formats

`./build/verify --cases data/native.jsonl` reads one compact JSON array of
27 decimal integers per line. Each record ends with a single LF. Positions
are zero-based and both matrices use row-major order.

| Positions | Contents | Bound on absolute value |
| --- | --- | ---: |
| 0–2 | Miller triple h | 1,000,000 |
| 3–11 | integer reciprocal matrix M | 16 |
| 12–20 | integer basis transformation U | 1,000 |
| 21–24 | SC, BCC, FCC, diamond intensities | 1, 4, 16, 64 |
| 25 | squared norm of Mh | 6,912,000,000,000,000 |
| 26 | signed determinant of U | 6,000,000,000 |

The Bragg and metric columns are independent tests using the same numbers.
Diffraction uses conventional indices. The metric uses primitive indices.
When M = cB, divide the squared norm by c² to recover the inverse squared
spacing for a nonzero triple. Zero tests the origin. The fixture cycles
through the nine rows of [lattices.jsonl](../data/lattices.jsonl) with
$c=1,1,1,1,3,3,6,28/5,6$ respectively. Each resulting matrix has integer
entries with gcd one.

The parser enforces input bounds before arithmetic. Each coordinate of Mh
lies between −48,000,000 and 48,000,000. Each cofactor of U has magnitude
at most 2,000,000. Thus signed 32-by-32 multiplication into a 64-bit lane
is exact for each product, including squares and final cofactor products.
The bounds in the table follow by adding three terms. This also bounds the
reference Gram expansion by nine terms of at most 768 × 10¹² each.

## Independent checks and timing

The reference computes Gaussian-integer sums from quarter-cell sites,
expands the Gram form and sums all six signed determinant terms. The kernels
use congruences, squared row products and a cofactor expansion. Two more
result columns encode the extinction mask (bits 0–3 in intensity order)
and the predicate that the determinant equals ±1.

The comparison covers every output byte and the unused lanes. The grid
runs from −32 through 32 on each axis. Boundary batches cover offsets 0–7
and lengths 0–17. Each path must detect a flip of each bit in all eight
output columns. Further tests corrupt the record syntax, input bounds and
claimed outputs.

Benchmarks rotate path order over nine samples. A sample measures process
CPU time for 4,096 calls on the same 1,024 rows after warmup. Output checks
run outside the timed interval. Reported speedups divide the scalar median
by the corresponding SIMD median. Automatic vectorization is disabled.
These timings measure warm batches and exclude parsing and verification.
