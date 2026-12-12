# Discrete verification records

From the repository root, run `make -C native build/check` and pipe rows
to `native/build/check --stream`. Each line contains 30 space-separated
decimal integers, up to 511 ASCII characters per row.
A full run requires both AVX2 and AVX-512F. The reader
checks the ranges before dispatch, and each output must match an independent
integer calculation on all three paths.

| Columns | Quantity | Inclusive range |
| --- | --- | --- |
| 1–9 | Three by three intensity mask, row by row | 0–4096 |
| 10 | Dose | 1–4096 |
| 11 | Print threshold | 0–4096 |
| 12–16 | Five real pupil samples in order | 0–4096, at least one positive |
| 17 | Pupil displacement in samples | 0–5 |
| 18 | Wavelength in tenths of a nanometre | 1–2000 |
| 19 | Numerical aperture in hundredths | 1–150 |
| 20 | Maximum permitted half-pitch in tenths of a nanometre | 0–20000 |
| 21 | Minimum required depth of focus in the same units | 0–20000 |
| 22–29 | Adjacency row for each of eight vertices | 0–255 |
| 30 | Proposed colours | 0–255 |

The four tests in a row are independent. In particular the blur stencil is
fixed, and is separate from the pupil used for the transfer calculation.
The mask, dose and threshold all use 4096 for unity.

The six output columns give the following results.

1. The weighted image sum $W$ uses the outer product of $(1,2,1)$ with
   itself. Divide by $16\cdot4096$ to obtain the normalised intensity.
2. The print bit is one when $W D\ge16\cdot4096 T$ for the input dose
   $D$ and threshold $T$.
3. The numerator $U=\sum_i p_i p_{i+q}$ is the autocorrelation of the
   real non-negative pupil $p$ at lag $q$, extended by zero.
4. The energy $E=\sum_i p_i^2$ gives the denominator. The discrete
   incoherent modulation transfer is $U/E$.
5. The window bit is one when both the resolution and focus requirements
   hold. For wavelength $L$, aperture $A$ and limits $C,F$ in the given
   integer units, the tests are $100L\le4CA$ and $10000L\ge2FA^2$.
   These use $k_1=1/4$ and $k_2=1/2$.
6. The colouring bit is one if every listed edge crosses the partition.
   Bit $j$ of row $i$ denotes an edge to $j$ and bit $j$ of the colour
   byte gives its colour. Vertex zero occupies the least significant bit.
   Pad a smaller graph with isolated vertices. A self-loop always fails.

The image comparison products are bounded by $2^{28}$, the pupil products
after summation by $5\cdot4096^2$, and the window products by
$2\cdot20000\cdot150^2=900000000$. All fit signed 32-bit lanes.

For example, a fully clear patch at the threshold and a uniform pupil shifted
by four samples give this input and output pair. Both process inequalities
hold at equality. The sole edge joins vertices zero and one.

```text
4096 4096 4096 4096 4096 4096 4096 4096 4096 4096 4096 4096 4096 4096 4096 4096 4 2000 100 500 1000 2 1 0 0 0 0 0 0 1
65536 1 16777216 83886080 1 1
```

The benchmark uses the same in-memory batch on each path. It rotates the
execution order across seven trials and reports median process CPU ticks
for 1024 passes over 8195 rows. Input construction, validation and output
comparisons are outside the timed interval. Each trial checks all six
output words after the last pass.

The fault tests flip each of the 32 bits in each of the six output fields
on each path. Each flip must give exactly one differing bit under the same
comparison used for clean batches. A separate test compiles nine individual
source edits, three per path. Each edited program must report a mismatch
in its designated field.
