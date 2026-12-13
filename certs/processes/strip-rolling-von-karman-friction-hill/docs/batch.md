# Batch format and decision bits

The batch checks proposed values for a two-cell pass. A row may satisfy
one equation and fail another. For example, an otherwise consistent row
can have the wrong exit velocity, or it can satisfy the small-angle rule
while failing the exact bite test. The verifier compares the **whole**
word with the independent rational answer, including its unused high bits.

The file consists of the four bytes `ROLL`, a row count in the range
1 to 1,048,576, and the column count 24. The two counts and everything
after them are little-endian unsigned 32-bit words. The 24 columns follow
in order, each containing one word per row. The final column holds the
expected masks. There is no padding.

## Inputs

The lower bound is 1 except where zero is explicitly allowed.

| Columns in file order | Upper bounds | Meaning |
| --- | --- | --- |
| R, h0, hn, h1 | 4096, 400, 400, 400 | Radius and three thicknesses |
| m, k | 32, 32 | Friction coefficient $\mu=m/k$, with zero allowed for m |
| L, b | 128, 128 | Contact length and distance from neutral section to exit |
| w, Y, V | 8, 32, 64 | Width, flow pressure and roll speed |
| n0, nn, n1, vd | 1,000,000 each | Three strip speeds $v_0,v_n,v_1$ as numerators over vd |
| p, s, c | 64, 64, 1024 | Neutral pressure $p_n=Yp/s$ and compliance $C=1/c$ |
| F, f | 80,000, 128 | Claimed load $J=F/f$ |
| Z, z | 65,536 each | Relative radius increase $I=Z/z$, with zero allowed for Z |
| U, u | 65,536 each | Claimed normalised torque $M=U/u=T/(RwY)$, with zero allowed for U |

The domain requires $h_0>h_n>h_1$, $h_0-h_1<2R$ and $0<b<L$.
[Admission checks](../native/domain.c) also cap the products below at
$2^{31}-1$, using 64-bit arithmetic. Juxtaposition means multiplication.

```text
(m (2R-d))²                  k² d (4R-d)              V vd hn
f w Y L (k (h0+h1)+m L)      Z c w d f                z F
4R (z+Z) d                   z (4L²+d²)               k U f w Y
m F u                        u m (p+s) L              2 k s U + u m (p+s) b
```

All remaining products fit by the field bounds. For example, the left
side of the mean-load check is at most $80000\cdot32\cdot800$, and
the positive sum in the power check is bounded by
$2\cdot32\cdot64\cdot400^2 +32\cdot128^2\cdot800$.
These bounds allow signed comparisons and low-word products without
losing any significant bits. The admission checks run before timing.

## Output

Put $a=h_0-h_n$, $e=h_n-h_1$, $d=a+e$, $H_0=(h_0+h_n)/2$,
$H_1=(h_n+h_1)/2$, $A=(Y+p_n)/2$, $\tau=\mu A$ and $q=h_nV$.
The two cell lengths are $L-b$ and $b$. A true statement sets its
bit, counting from the least significant bit at zero.

| Bit | Statement |
| ---: | --- |
| 0 | The circular bite criterion holds, including equality |
| 1 | $d>\mu^2R$ |
| 2 | $\tan\alpha=\mu$ |
| 3 | The rounded drive is at least the rounded resistance |
| 4 | Bit 3 is set and bit 0 is clear |
| 5 | $4L^2=d(4R-d)$ |
| 6 | $4b^2=e(4R-e)$ |
| 7 | $h_0v_0=h_nv_n$ |
| 8 | $h_nv_n=h_1v_1$ |
| 9 | $v_n=V$, giving zero traction by convention |
| 10 | $v_0<V<v_1$ |
| 11 | $(v_1-V)/V=e/h_1$ |
| 12 | $(V-v_0)/V=a/h_0$ |
| 13 | $p_n>Y$ |
| 14 | $H_0(p_n-Y)=-Ya+2\tau(L-b)$ |
| 15 | $H_1(p_n-Y)=Ye+2\tau b$ |
| 16 | $J>YwL$ |
| 17 | $J=YwL(1+\mu L/(h_0+h_1))$ |
| 18 | $J=wLA$ |
| 19 | $I=CJ/(wd)$ |
| 20 | $h_0+h_1\le RCY\mu$, the gauge obstruction |
| 21 | $L^2<R(1+I)d-d^2/4$ |
| 22 | $M=\tau(L-2b)/Y$ |
| 23 | The torque from the two tractions supplies the plastic and frictional powers |
| 24 | $M<\mu J/(wY)$ |
| 25 | The rounded drive and resistance coincide |
| 26 | $h_0+h_1=RCY\mu$ |
| 27–31 | Always clear |

For bit 23 the [rational oracle](../batch.py) sums work and heat as
in the [derivation](mechanics.md). The native kernels cancel the common
positive flux and clear the two gaps. The remaining identity is

$$
2ksh_nd + m(p+s)b(h_0+h_n) = m(p+s)(L-b)(h_n+h_1).
$$

Only bits 3, 4 and 25 depend on floating-point operations. The reference
rounds fractions to the nearest representable value after each operation.
The native kernels use binary32 with contraction and fast arithmetic
transformations disabled. The exact decision in bit 0 is independent of
these operations.

The [scalar kernel](../native/scalar.c) handles one row at a time.
The [packed kernels](../native/packed.c) handle eight or sixteen rows
and pass the remainder to the scalar kernel. They never read past the end
of a column. Each column has a separate allocation. The runner exercises
both ends of the table for every length from 0 to 64, including unaligned
starts and every vector remainder. Output words start as the complement
of the expected result, so even a missed write of a zero mask fails.
