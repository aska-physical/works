# Exact integer sweeps

The kernels in [bvd.h](bvd.h) evaluate the same port with and without motional
resistance. They use signed 32-bit lanes. Use the rational oracle for points
outside this grid or for quantities which cannot be encoded exactly. Rounding
an input to the grid can change the response near a pole.

## Encoding a sweep

Choose an integer scale $D$ independently at each positive angular frequency.
Pack five integer fields in this order.

| Field | Value | Limits |
| --- | --- | --- |
| Scale | $D$ | $1 \le D \le 20000$ |
| Detuning | $d=D(\omega^2 L_m C_m-1)$ | $-D < d \le D$ |
| Loss | $e=D\omega R_m C_m$ | $e \ge 0$ |
| Shunt | $k=C_0/C_m$ | $1 \le k \le 10000$ |
| Load | $h=C_L/C_m$ | $1 \le h \le 10000$ |

Here $k$ denotes a capacitance ratio. Also require $-D \le kd \le 2D$ and
$ke \le D$. Store field $f$ of row $i$ at index $fn+i$ of a flat array for
$n$ points. Supply separate input and output buffers of $5n$ and $15n$ words.
Call `bvd_valid` before invoking any kernel. Its checks use wider arithmetic
and are excluded from timing. The caller checks processor support before
calling either vector kernel. Unaligned vector loads and stores permit any
positive length, with the final partial group handled by the scalar code.

For example, take $L_m=C_m=1$, $R_m=1/120$, $C_0=10$, $C_L=50$ and
$\omega=121/120$ in coherent units. The tuple $(14400,241,121,10,50)$ gives
positive reactance. The ratio $\omega^2/\omega_s^2=14641/14400$ lies just
above the lossless loaded ratio $61/60$.

## Decoding a row

The first four outputs are the integers

$$
A=De,\qquad B=Dd-k(d^2+e^2),\qquad U=d^2+e^2,\qquad
V=(D-kd)^2+(ke)^2.
$$

The normalised admittance and impedance follow directly from the branch
impedance $(e+jd)/D$ in units of $1/(\omega C_m)$.

$$
\frac{Y}{\omega C_m}=\frac{A-jB}{U},\qquad
\omega C_m Z=\frac{A+jB}{V}.
$$

A zero denominator flags an infinite port quantity. The fifth field is
the sign of $B$ except at an impedance pole, where it is 2. The next four
fields repeat $B,U,V$ and the sign for $e=0$, with $A=0$ implicit.

The last six fields form two triples.

- The first gives $k+h+1$, $k+h$ and the sign of $d(k+h)-D$. Their quotient
  is the lossless loaded squared frequency relative to series resonance.
  The sign compares the operating squared frequency to that load point.
- The second gives $D(D+d)$, $(ke)^2$ and the sign of their difference
  after multiplying the denominator by four. Their quotient is $M^2$ for
  positive loss. At zero loss the denominator vanishes and the comparison
  gives the limit $+1$. The obstruction applies when the comparison is
  non-positive. A positive comparison alone does not prove oscillation.

## Integer bounds

The input limits imply $|D-kd| \le 2D$, $U \le 2D^2$ and $V \le 5D^2$.
Also $kU \le 3D^2$ because $|kd| \le 2D$ and $ke \le D$.
Thus $|B| \le 4D^2$ and the ideal numerator $|d(D-kd)| \le 2D^2$.
The merit comparison uses operands at most $4D^2$. The largest load
product is at most $20000D$. Every arithmetic intermediate fits because
$5(20000)^2=2000000000 < 2^{31}$.

## Verification and timing

From the repository root, `make native-check` runs the following checks.
Both vector instruction sets are required and a missing one fails the run.

- `native-test` compares all 15 output words for each pair of paths and
  against [an independent rational calculation](vectors.py) that takes
  complex reciprocals in physical units. The 26,931 rows cover 2,852
  fixed designs at six frequencies apiece, 9,751 high shunt ratios and
  68 boundary cases. These include both lossless singularities, shunt
  cancellation and the exact merit threshold. Lengths 1 to 31 exercise
  all vector remainders.
- `native-sanitise` repeats the checks with address and undefined behaviour
  instrumentation in the driver and all three kernels.
- `native-mutations` changes one source expression at a time, recompiles
  the affected path and checks for a numerical mismatch in that path.
  Compilation failures, crashes and timeouts fail the test.
- `native-benchmark` reports median process CPU times for seven single-thread
  trials per path. Each trial runs 1,024 complete sweeps. The order rotates
  after a warm-up. Separate compilation without link-time optimisation keeps
  the calls observable. All fields from the last sweep of each trial are
  checked outside the timed interval.
