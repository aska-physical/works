# Scaled-integer verification

The full build needs a 64-bit x86 processor with AVX2 and AVX-512F
enabled by the operating system. The driver checks for both before
calling a vector kernel. Use a C11 compiler with the corresponding
intrinsics, AddressSanitizer and UndefinedBehaviourSanitizer. The
[makefile](../Makefile) uses GCC options. Run from the repository root.

```sh
make native sanitize
make native-mutations
make benchmark
```

## Calling the kernels

[The header](dma.h) declares three implementations of the same operation.
The scalar object disables automatic vectorisation. The vector objects
use eight or sixteen 32-bit lanes. Input and output are disjoint arrays,
each laid out one whole column at a time. Entry $i$ in column $j$ has
index $jn+i$ for $n$ rows. The kernels accept unaligned arrays and copy
a final partial vector through bounded local buffers.

Use a common modulus unit for all springs. For a branch of weight $G_k$
write $\omega\tau_k=a_k/b_k$ with $a_k\ge0$ and $b_k>0$. Set
$d_k=a_k^2+b_k^2$. A single branch contributes storage and loss
numerators $G_k a_k^2$ and $G_k a_k b_k$ on denominator $d_k$.
A missing branch uses $(G_k,a_k,b_k)=(0,0,1)$.

| Input columns in order | Meaning |
| --- | --- |
| $A,h$ | Equilibrium modulus and positive integer root $h^2=A(A+G_1)$ |
| $G_1,a_1,b_1$ | First branch, also used for the single solid |
| $G_2,a_2,b_2$ | Optional second branch |
| $G_3,a_3,b_3$ | Optional third branch |
| $e$ | Strain amplitude in millistrain |

The first four results describe the Zener solid consisting of the
equilibrium spring and first branch. The remaining four describe the
entire spectrum, including that same equilibrium spring exactly once.

| Output columns in order | Meaning |
| --- | --- |
| $S_z,L_z,D_z$ | Storage and loss numerators on denominator $D_z=d_1$ |
| $G_1 S_z-2h L_z$ | Non-negative loss-tangent residual, zero exactly at the peak |
| $S,L,D$ | Combined numerators on denominator $D=d_1d_2d_3$ |
| $E=e^2 L$ | Cycle work per unit volume is $\pi E/(10^6 D)$ |

The maximum loss tangent is $G_1/(2h)$. The residual avoids division.
[The reference calculation](../tests/sweeps.py) checks it independently
as $m G_1(q a_1-p b_1)^2$ when $A=mp^2$ and $A+G_1=mq^2$.

## Range contract

Call `dma_valid` on each twelve-word row before packing it. The raw
[kernels](dma.c) rely on this check. [The validator](bounds.c) requires
$A,G_1>0$, the exact square root above, valid labels for missing branches
and a common static or dynamic state for all active branches. All inputs
are unsigned. The unbounded rational implementation supports more than
three branches and also handles the static fluid and signed-weight example.

With $U=2^{32}-1$, require that each of the following fit in one word.

$$
(A+G_1+G_2+G_3)D,\qquad G_1 S_z,\qquad 2h L_z,\qquad e^2 L.
$$

Each branch numerator is at most its weight times its denominator.
All denominator factors are at least one, so the first bound covers
all intermediate parallel sums and products as well. The peak subtraction
is non-negative by the [square identity](../PROOFS.md#loss-tangent-maximum).
The energy kernel multiplies loss by strain twice, which also handles
zero loss and large strain. The validator uses wider arithmetic and
division before multiplying wherever a wider product could overflow.

## Sweep and measurements

The sweep uses coprime integers $1\le p<q\le5$ and $m$ equal to 1 or 2.
The equilibrium modulus is $mp^2$. Keep the first one, two or three
weights from $m(q^2-p^2),mq,mp$, with reference times of 1, 1/2 and
2 seconds. Temperatures of 0, 20 and 40 °C multiply all times by 2, 1
and 1/2 respectively. These are synthetic shift factors for exercising
time–temperature superposition.

Each of 54 spectra is evaluated at the three temperatures, 44 distinct
angular frequencies $a/b$ in lowest terms with $0\le a\le8$ and
$1\le b\le8$, and amplitudes of 0, 1 and 2 millistrain. Three additional
rows probe the upper word range and a near-peak residual of 3. This gives
21,387 cases, including 450 exact peaks and 486 static cases. Some
temperature and frequency pairs share the same reduced frequency, leaving
11,343 distinct input rows.

The driver compares every output word with the rational reference by
counting differing bits. It also checks lengths from 0 to 31 and looks
for writes past the last result. Both optimised and sanitised builds
must pass. [The mutation suite](../tests/native_mutations.py) compiles
nine altered expressions separately for each path and one truncated
tail copy for each vector path. A kill requires a numerical mismatch in
the altered path. A failed build or crash fails the suite.

The benchmark rotates the order of the paths across seven trials.
Each trial times 768 passes over the sweep, or 16,425,216 rows per path.
The driver uses `clock()` to measure single-threaded process CPU time.
Parsing, validation and result checks lie outside the timed region. Each
reported speedup divides the scalar median by the corresponding vector
median. Cache size and sustained clock frequency affect the result.
