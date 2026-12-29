# Scaled integer kernels

Each call processes rows in the half-open interval `[first, end)` within
a block of 8,207 rows. Each column is a contiguous array of signed 32-bit
integers. The three entry points in [engine.h](engine.h) use the same
[equations](equations.inc), with one, eight or sixteen rows per iteration.
Both vector paths use unaligned loads and stores. Any incomplete vector
passes to the scalar path, which has automatic vectorisation disabled.

## Input contract

The driver checks the following inclusive limits before calling the kernels.
A caller supplying its own block must also respect them. Each row combines
an operating point with a separate example of a pair of legs.

| Columns | Allowed values | Physical meaning |
| --- | --- | --- |
| `s, r, k` | 1–8, 20–400, 1–300 | $S=s/100$ V/K, $R=r/100$ Ω and $K=k/100$ W/K |
| `tc, dt, i` | 240–320, 1–100, 1–40 | Cold temperature and span in kelvin, current in amperes |
| `p, q` | $1\le q<p\le32$ | Proposed optimum generator load ratio $m=p/q$ |
| `a, b, c, d` | 1–7 each | Thermal conductivities $a^2,c^2$ in tenths of W/(m K), resistivities $b^2,d^2$ in µΩ m |
| `x, y` | 1–64 each | The two area-to-length ratios in a common unit |

## Reading the results

* Divide `QC` and `WORK` by 200 to obtain net cooling and input power
  in watts. Their ratio is the signed coefficient of performance (COP).
* The `_N` and `_D` columns give the numerator and denominator of an
  unreduced fraction. `POWER` is matched-load power in watts and
  `MATCHED_ETA` is efficiency at that same load.
* Accept `BEST_ETA` and `BEST_COP` only when `SQUARE_GAP` vanishes.
  This tests $2rk(p^2-q^2)=s^2 q^2(2T_c+\Delta T)$ exactly.
  The optimum COP uses current $S\Delta T/[R(m-1)]$. A non-positive
  numerator means that no positive cooling is possible at this span.
* `KR_N / KR_D` gives the product of thermal conductance and electrical
  resistance. `OPTIMUM` gives its minimum. `EXCESS / KR_D` gives their
  difference, zero precisely when $adx=bcy$. Multiply each of these
  three quantities by $10^{-7}$ for V²/K.

## Why the words fit

Write $h=T_c+\Delta T\le420$. The following bounds cover the partial
products as well as their combinations. Even the largest is below
$2^{31}-1$, so the low 32 bits of every vector product are sufficient.

| Quantity | Bound on absolute magnitude |
| --- | --- |
| Twice the scaled Peltier term, Joule term, twice the leak | 204,800, 640,000, 60,000 |
| Net cooling, drive power | 904,800 and $2(8·100·40+640000)=1344000$ |
| COP optimum numerator and denominator | $32(320+420)$ and $100·64$ |
| Power numerator and denominator | $800^2$ and $400^2$ |
| Matched efficiency numerator and denominator | $2·64·100$ and $64·4·420+8·400·300$ |
| Optimum efficiency numerator and denominator | $100·32$ and $32(420+320)$ |
| Square residual | $2·400·300·32^2+64·32^2·740$ |
| Each leg sum, product numerator, denominator | $2·49·64=6272$, $6272^2$, $64^2$ |
| Minimum and excess numerator | $98^2$ and $6272^2+64^2·98^2$ |

## Verification and timing

[The reference calculation](lanes.py) evaluates the heat balances using
fractions, including at the two different generator loads. It writes the
14 input columns followed by all 15 reference columns as little-endian
words. Two current sweeps cross the simple roots at 2 A and 14 A and
touch a double root at 4 A. The remaining cases sample exact square
ratios by factoring the required resistance–conductance product.

Both the sanitised and optimised builds compare every output bit against
the reference and the scalar result. They also exercise guarded intervals
of lengths 0 through 33 and change each proposed load ratio to test the
residual. The optimised build compiles one [arithmetic alteration](mutate.py)
per output per path. Each of the 45 variants must produce a discrepancy
in the specified column.

After warm-up, seven trials rotate the execution order. Each timed section
runs 1,024 full passes on a single thread. The driver checks the final
output of each trial outside the timed section. Speedups divide the
scalar median process CPU time by each path's median.
