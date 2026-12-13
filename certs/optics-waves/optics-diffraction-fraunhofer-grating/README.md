# Fraunhofer diffraction and grating certificates

For a grating with $d/a=5/2$, every fifth nonzero principal order vanishes.
At normal incidence with $d<\lambda$, even the first order is evanescent.
These are different obstructions. One sets the slit envelope to zero.
The other rules out a real outgoing direction.

This repository checks both effects, the finite-array interference pattern,
reflection geometry and spectral resolution. It assumes coherent, equal,
uniformly illuminated slits in the scalar Fraunhofer regime. Intensities
use one slit's on-axis intensity as the unit.

## Run

On Linux, use Python 3.10 or later, Make, `sha256sum` and a C11 compiler
with the target attributes, intrinsics and sanitizers used in the Makefile.
Python uses only its standard library. Verification works offline.

```sh
make check
make bench
```

`make check` sets `OMP_NUM_THREADS=1`. It checks [SHA256SUMS](SHA256SUMS),
regenerates all seven files in a temporary directory, compares every byte,
and runs the Python checks with `-I -B`, `-I -O -B` and `-I -B -W error`.
It runs the native checks in optimized and ASan+UBSan builds.
`make regen` explicitly rewrites the data and manifest. `make clean` removes
the two binaries.

| File in `data/` | Rows | What the independent verifiers check |
| --- | ---: | --- |
| `kernel.jsonl` | 23 | 2,139 rational samples, 276 dark phases, 253 secondary maxima, 299 DFT bins |
| `grating.jsonl` | 280 | 3,110 orders including 170 grazing, 1,120 evanescent and 350 in-band extinctions |
| `irrational.jsonl` | 192 | Strict bounds on the phase for four irrational width ratios |
| `blaze.jsonl` | 48 | Facet reflection, including 16 Littrow alignments |
| `rayleigh.jsonl` | 276 | 552 doublets each inside, on and beyond the first null |
| `overlap.jsonl` | 490 | 34 coincident directions, including zero-order pairs |
| `drift.jsonl` | 12 | Correctly rounded binary32 operations near a principal peak |

Rationals are reduced strings such as `"-2/5"` or `"1"`. Coefficient lists
start at the constant term. Bit patterns are unsigned integers. Each line
is one compact JSON object with sorted keys and a final LF. The generators,
Python verifiers and C implementation share no computation code.

## Array factor and DFT

Let $s_i=\sin\theta_i$, $s=\sin\theta$, $\beta=\pi d(s-s_i)/\lambda$,
$x=\cos\beta$ and $y=2x^2-1$. Adjacent slits differ in phase by $2\beta$.
For $2\le N\le24$, [verify_kernel.py](verify_kernel.py) checks

$$
I_N(x)=\left|\sum_{k=0}^{N-1}e^{2ik\beta}\right|^2
=N+2\sum_{j=1}^{N-1}(N-j)T_j(y)
=U_{N-1}(x)^2.
$$

It also checks $(1-y)I_N(x)=1-T_N(y)$, giving the quotient for $y\ne1$.
At $x=\pm1$, $U_{N-1}(x)=N x^{N-1}$ and $I_N=N^2$.
Equality in the triangle bound on the phasor sum requires all phases
to agree, so these are precisely the principal peaks.

[generate.py](generate.py) uses a binomial expansion for $U$.
The verifier uses recurrences, ordered slit pairs and a direct phasor sum
in the basis $1,i\sin(2\beta)$. The last norm has degree at most $4(N-1)$
in $x$ before cancellation. All compared polynomials have degree at most
92. Agreement at the 93 distinct rationals in $[-1,1]$ of denominator at
most 12 proves the identities for every $x$ by the polynomial root bound.

For $1\le p<N$, the generator folds a cyclotomic polynomial to obtain the
primitive integer minimal polynomial of $\cos(\pi p/N)$. The verifier works
modulo $z^{2N}-1$. The product of $1-z^d$ over proper divisors $d$ of $2N$
kills precisely the nonprimitive roots. After multiplying by this product
and clearing denominators, both the submitted factor and $U_{N-1}$ vanish
at $(z^p+z^{-p})/2$ in the ring. For $r=2N/\gcd(p,2N)$, primitive conjugates
of order $r$ pair under inversion, so the checked degree $\varphi(r)/2$
and primitive content fix the factor up to its chosen positive sign.

The $N-1$ distinct roots exhaust $U_{N-1}$. Each internal gap contains a
positive maximum of its square. Each such maximum uses a root of $U'_{N-1}$,
whose degree is $N-2$. This gives exactly $N-2$ secondary maxima in one
period of the **array factor**. The DFT grid has $2\beta=2\pi j/N$.
Its intensities are $N^2,0,\ldots,0$, so the mean is $N$, the count of
ordered slit pairs with equal indices modulo $N$.

## Orders, extinction and reflection

[verify_optics.py](verify_optics.py) solves $d(s_m-s_i)=m\lambda$ by
checking path differences. With $d,\lambda>0$ and $|s_i|\le1$ the
geometric range is

$$
\left\lceil -\frac{d(1+s_i)}{\lambda}\right\rceil
\le m\le
\left\lfloor\frac{d(1-s_i)}{\lambda}\right\rfloor .
$$

The inclusive count is $m_{\max}-m_{\min}+1$, before extinction.
A second scan covers every possibility since $|m|\lambda\le2d$.
Two extra orders at each end test cutoff. The rational quantity
$k_z^2/k^2=1-s_m^2$ is zero at grazing and negative outside the range.
At normal incidence and $d<\lambda$, every $m\ne0$ satisfies
$1-(m\lambda/d)^2\le1-(\lambda/d)^2<0$. Only order zero propagates.

For a rectangular slit, multiply the array factor by
$(\sin\alpha/\alpha)^2$, with $\alpha=(a/d)\beta$. At a principal order
write $t=\alpha/\pi=mq/p$ where $d/a=p/q>1$ in lowest terms.
The envelope equals one at $m=0$. It vanishes exactly when $m\ne0$
and $p$ divides $m$, including every second or third order for ratios
2 or 3. The flag `missing` describes this algebraic condition even outside
the geometric range.

For nonintegral $t$, set $r=\mathrm{dist}(t,\mathbb Z)$. Concavity gives
$|\sin(\pi t)|\ge2r$. Since $\pi<4$, the normalized intensity at that
direction lies in $[r^2/(4t^2),1]$. The verifier checks these bounds by
integer residues. For irrational $d/a$, nonzero integer $m$ cannot make
$t$ integral. The irrational fixtures encode $(d/a)^2$ as a rational
nonsquare and bracket $t^2$ strictly between consecutive squares.

The reflection fixtures use signed tangential components and a unit
facet normal. Specular reflection preserves the facet-tangent component
and reverses the normal component. In Littrow the outgoing ray reverses
the incoming ray, so $\sin\theta_L=s_m=-s_i$ and $2d\sin\theta_L=m\lambda$.
The blaze check certifies directional alignment only. Efficiency and
polarization require additional physics.

## Spectral resolution

Fix a nonzero order $m$. At the peak of $\lambda_2$ the first line's
phase in units of $\pi$ is $u=m\lambda_2/\lambda_1$. Its first array
zeros about order $m$ are at $m\pm1/N$. Thus

$$
N|u-m|=|m|N\frac{|\lambda_2-\lambda_1|}{\lambda_1}.
$$

A value below one places the second peak strictly inside the first
central lobe. Equality gives $\Delta\lambda_{\min}=\lambda_1/(|m|N)$
and $R=|m|N$. This criterion assumes observable, unextinguished peaks.
The trials approach both boundaries at half, one and one-and-a-half
times the limiting spacing.

At fixed spacing and incidence, two real outgoing directions coincide
exactly when $m_1\lambda_1=m_2\lambda_2$. Order 2 at 400 nm coincides
with order 1 at 800 nm. An order-sorting filter can separate them.
For the free spectral range, take $\lambda$ as the short edge.
The long edge in order magnitude $h=|m|$ meets the short edge in
magnitude $h+1$ on the same side. Solving
$h(\lambda+\Delta)=(h+1)\lambda$ gives $\Delta=\lambda/h$.
Order zero has no chromatic dispersion.

## Binary32 cancellation

[verify_drift.py](verify_drift.py) uses rational bounds for $\pi$ from
Machin's formula, alternating series for sine and exact rounding cells.
Write $\mathrm{RN}$ for nearest-even binary32 rounding. For
$\beta=m\pi+10^{-5}$, $b=\mathrm{RN}(\beta)$ and $v=\mathrm{RN}(Nb)$,
the stored ratio is $\mathrm{RN}(\mathrm{RN}(\sin v)/\mathrm{RN}(\sin b))$.
All 12 cases exceed 0.5% relative amplitude error. At $m=64,N=7$ the
ratio is $1989879/131072$ (about 15.18) while the true amplitude is
between 6.99999999 and 7.

Both rounded cosines of $2v$ and $2b$ equal one, giving $0/0$ in the
cosine quotient. At $m=64$ the naive reduction $b-\mathrm{RN}(m\pi)$
also gives zero, producing $0/0$ in a sine quotient of the reduced phase.
The unreduced rounded sine denominator is nonzero.

The nearby phase $m\pi+2\arctan(1/200000)$ rounds to the same $b$ and has
rational cosine $(-1)^m\,39999999999/40000000001$. Its exact $U$ value
is stored as a fraction. Only at the peak does the magnitude reach $N$.

## Native verifier and timings

[native/engine.c](native/engine.c) dispatches at runtime to scalar, AVX2
or AVX-512F functions. Every supported implementation runs against the
independent [C verifier](native/verify.c). The release build disables
automatic loop vectorization. Unsupported instruction sets are skipped.

* For $c=x/t$, compute $Q_j=t^j U_j(c)$ with $Q_0=1$, $Q_1=2x$ and
  $Q_j=2xQ_{j-1}-t^2Q_{j-2}$. Scan $|x|\le t\le64$, $t>0$, for every
  $N$ in the grid. With $Nt^{N-1}\le2^{31}-1$, 20,984 cases return
  $Q_{N-1}$ and its square. An overlapping 40,943 cases use the wider
  limit $\lfloor(2^{63}-1)/128\rfloor$ and return amplitude only.
  The wide multiply uses two unsigned partial products per lane.
* The reference extracts the coefficient of $y$ in $(x+y)^N$ with
  $y^2=x^2-t^2$ and checks the square by independent autocorrelation.
  The bounds $|Q_j|\le(j+1)t^j$ and $|T_j(c)|\le1$ keep intermediates in
  range. The wide limit also covers the extra factor $t$ in the reference.
* For 1,998,776 order cases, compare cutoff sign, extinction and $|m|N$
  as signed 64-bit integers. Zero is the resolution sentinel at $m=0$.
  With $w=|m|a<2^{32}$, the SIMD quotient estimate uses the precomputed
  $\lceil2^{32}/d\rceil$. Its error before flooring is below one, so
  every exact multiple survives. Multiplication back by $d$ rejects
  nonmultiples. The reference reduces the period by a greatest common divisor.

The verifier checks tails and inactive lanes. It flips every bit in
15 active lanes of each output, including scalar remainders.
[Mutation tests](tests/reproduce.py) also change 15 generator expressions
and compile five faulty C engines in temporary directories. Each must
fail its designated check. The Python verifiers reject 577 additional
corruptions per mode.

`make bench` reports median CPU time and speedup over scalar for seven
trials of 2,097,152 rows each. It rotates engine order and reuses 256
prepared rows. Wave trials use $N=16$ with $t=3$ and $t=10$. Timings
exclude data preparation, validation and I/O.

Licensed under [Apache-2.0](LICENSE).
