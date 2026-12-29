# Integer forward kinematics

Build the C program for the baseline host ISA. GCC compiles the two functions
marked `AVX` for AVX-512F. On x86 the runtime CPU feature check includes OS
support for the vector register state. Other targets with a 128-bit integer
type use the scalar implementation. The timer uses POSIX `CLOCK_MONOTONIC`.

```sh
make build/opt/kernel
python3 -I -B python/kernel.py 4096 >build/python.bin
build/opt/kernel --scalar 4096 >build/scalar.bin
build/opt/kernel --bench 4096 >build/auto.bin
cmp build/python.bin build/scalar.bin
cmp build/python.bin build/auto.bin
```

The only batch sizes are 4096, 16384 and 65536. Each output row holds eight
little-endian signed 32-bit numerators in real then dual order, scalar first
in each quaternion. Divide by $25^6=244140625$ for the exact pose. There is
no header or padding. The C program writes dispatch and timing data to stderr.
`--scalar` bypasses the vector kernel on every host.

## Input and independent checks

The benchmark uses its own fixed serial chain. Joint axes are Z, Y, Y, X, Y, X.
After each rotation, apply the local translation given by twice the corresponding
vector in $(e_z,2e_x,2e_x,e_x,e_y,e_x)$. For zero-based chain $i$, read the six
decimal digits of $(104729 i + 271828) \bmod 10^6$ from left to right, retaining
leading zeros. The multiplier is coprime to the modulus, so these joint tuples
are distinct within each batch. The smaller batches are prefixes.

In digit order 0 through 9 the numerator pairs for half-angle cosine and sine are

```text
(25,0) (24,7) (24,-7) (20,15) (20,-15) (15,20) (15,-20) (7,24) (7,-24) (0,25)
```

For axis $e$, pair $(c,s)$ and pure half-translation $p$, each input motor is
$(q,qp)/25$ with $q=(c,se)$. C verifies both unit equations and a norm bound on
each input. A separate wide-integer oracle composes the six motors by multiplying
basis elements, checking additions and narrowing. It verifies the final unit
equations. Both fast paths use component formulas and compare **every** result
against the oracle. Python independently appends a rotation and a translation in
two steps, $(r,d)\mapsto(rq,dq)\mapsto(rq,dq+(rq)p)$, using unbounded integers.

## Why the signed lanes suffice

Let $R_j,D_j$ be the real and dual numerator quaternions after $j$ links, and
$H_j$ the sum of the first $j$ half-translation lengths. Quaternion norm
multiplicativity and the triangle inequality give

$$
\|R_j\|=25^j,\qquad
\|D_j\|\le 25\|D_{j-1}\|+25\|p_j\|\,\|R_{j-1}\|\le 25^j H_j.
$$

Each component of a Hamilton product is a signed dot product with permuted
indices. Cauchy–Schwarz bounds every partial sum, including a single product,
by the product of the operand norms. Adding the two dual contributions gives
the same bound as above. Thus every intermediate magnitude is at most
$8\cdot25^6=1953125000<2^{31}$. The low 32 bits from `vpmulld` retain the
entire signed result. This bound depends on the stated input domain and chain
length.

## Timing scope

Each timing measures five compositions per chain with inputs already laid out
for its kernel. Scalar C takes contiguous chains. AVX-512F takes packets of
16 chains with one vector per component. Generation, packing, validation,
wide arithmetic, output comparison and serialization are outside the timed
interval. Both paths run once before timing. Each of 15 trials covers
131072 chains per backend through repeated batches, alternating backend
order between trials. C compares the last batch from each trial, reports
median nanoseconds per batch, and truncates the ratio of medians to three
decimal places. A scalar-only run reports no speedup.
