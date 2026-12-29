# Acoustics and elastodynamics certificates

Check stability, directional wave speeds, Rayleigh roots and lossless pressure
transmission with exact rational arithmetic. Compare a 2D staggered-grid
integrator against an integer reference, one field value at a time.

Python needs only its standard library. The C11 code independently
computes determinants, contracts the acoustic tensor, checks root brackets
and pressure amplitudes, and advances the grid. No network access or
downloaded data is needed.

## Run

Use a Linux shell, Python 3.10 or newer, Make, a C11 compiler with
`-fno-tree-vectorize` support and `sha256sum`. The default build selects
available x86 vector paths at runtime. Scalar execution works independently.

```sh
make verify          # build and replay all 72 records
make check           # integrity, three Python modes, benchmarks and native checks
make sanitize        # optional address and undefined-behavior instrumentation
make bench           # repeat timings for this machine
```

`make check` sets `OMP_NUM_THREADS=1` and `WEIGHTS=0`. It runs Python with
`-I -B`, `-I -O -B` and `-I -B -W error`. The build uses
`-O3 -std=c11 -Wall -Wextra -Werror` and disables automatic vectorization to keep a scalar
baseline. `make scalar` compiles out the vector paths entirely.

| Contents of [the catalogue](data/certificates.jsonl) | Records | Verified result |
|---|---:|---|
| Stiffness and Christoffel pairs | 47 | 40 positive stiffness matrices, 7 obstructions, 44 positive acoustic tensors |
| Isotropic speed and Rayleigh proofs | 12 | One root in $(0,1)$ per case, bracket width $2^{-48}$ |
| Pressure scattering | 9 | Unit outgoing flux, including a matched quarter wavelength |
| Fixed-point rollouts | 4 | All five planes match on every available path |

The replay checks a fixed catalogue. Each JSON line contains the inputs and
proof, with reduced nonintegral rationals written as strings. The verifier
regenerates the proofs and compares canonical bytes, including line order
and the final newline. It rejects extra keys, alternate encodings and missing
records. To reproduce the complete file independently of the stored bytes, run

```sh
python3 -I -B verify.py --emit > build/replay.jsonl
cmp data/certificates.jsonl build/replay.jsonl
python3 -I -B verify.py build/replay.jsonl
```

`SHA256SUMS` covers every tracked file except itself. `make integrity` checks
the hashes and, in a Git checkout, also checks coverage against the index.

To check a different material, run this example from the repository root.

```sh
python3 -I -B - <<'PYTHON'
import sys
from fractions import Fraction as Q
sys.path.insert(0, "src")
from elasticerts.elasticity import acoustic, stiffness
from elasticerts.waves import rayleigh

solid = stiffness("cubic", (11, 2, 3))
print(solid["ldl"]["minors"])
print(acoustic(solid["matrix"], (1, 1, 0))["modes"])
print(rayleigh(Q(1, 4))["interval"])
PYTHON
```

## Stiffness and propagation

[The elasticity module](src/elasticerts/elasticity.py) takes integers and
`Fraction` values. Use engineering shears in Voigt order 11, 22, 33, 23, 13, 12.
Each successful factorization gives $C=LDL^T$ with positive pivots and
leading minors $\Delta_k=\prod_{j=1}^k d_j$. At the first nonpositive pivot
the proof stops and supplies a nonzero $v$ with $v^TCv=d_k\leq0$.

| Family | Independent strict stability checks |
|---|---|
| Isotropic | $\mu>0$, $3\lambda+2\mu>0$, hence $-1<\nu<1/2$ |
| Cubic | $C_{11}>\lvert C_{12}\rvert$, $C_{11}+2C_{12}>0$, $C_{44}>0$ |
| Transversely isotropic about axis 3 | $C_{11}>\lvert C_{12}\rvert$, $(C_{11}+C_{12})C_{33}>2C_{13}^2$, $C_{44}>0$ |
| Orthotropic | Three positive leading minors of the normal block and three positive shear moduli |

For $f=c_P^2/c_S^2=2(1-\nu)/(1-2\nu)$ the code checks the coefficient
identities behind

$$
f'=\frac{2}{(1-2\nu)^2},\qquad
f-\frac43=\frac{2(1+\nu)}{3(1-2\nu)}.
$$

Both are positive on the entire open stability interval. The infimum
$4/3$ is approached at $-1$ and never attained. At $\nu=-1/2$ the ratio
is $3/2$.

For any nonzero rational direction $n$, Python forms
$\Gamma_{ik}=C_{ijkl}n_jn_l$ by indexing the tensor. C forms $B^TCB$
using the engineering strain map $B(n)u$ and expands determinants by
cofactors. For nonzero $u$, the symmetric part of $u\otimes n$ is nonzero,
so positive strain energy implies $\Gamma>0$. Squared speeds are the
eigenvalues divided by $\rho(n\cdot n)$ for $\rho>0$.

There are three positive speeds counted with multiplicity. Repeated shear
speeds are allowed, so strict hyperbolicity in the distinct-root sense
does not follow. The code checks pure longitudinal and transverse
polarizations on symmetry axes. Oblique anisotropic modes can be mixed.

| Example | Exact result |
|---|---|
| Isotropic $(\lambda,\mu)=(-1,2)$, $n=(3/5,4/5,0)$, $\rho=3/2$ | $\det C=128$, squared speeds $2,4/3,4/3$ |
| Cubic $(C_{11},C_{12},C_{44})=(2,3,4)$, $n=(1,1,0)$, $\rho=1$ | $\Delta_2(C)=-5$, $\Delta_2(\Gamma)=-13$, transverse squared speed $-1/2$ |
| Isotropic $(-2,3)$, $n=(1,0,0)$ | $\Delta_3(C)=0$ while $\det\Gamma=36$ |

## Rayleigh roots and pressure transmission

[The surface and interface module](src/elasticerts/waves.py) uses
$g=c_S^2/c_P^2\in(0,3/4)$ and $r=(c_R/c_S)^2$ for a homogeneous isotropic
half-space with a free surface. The polynomial is

$$
P(r)=r^3-8r^2+8(3-2g)r-16(1-g).
$$

$P(0)<0$ and $P(1)=1$. The third Sturm polynomial
$\frac{16}{9}[(6g-1)r-g-3]$ is negative at both ends. The first three
signs change twice at zero and once at one, skipping any zero derivative.
A final constant contributes equally at both ends. This proves uniqueness
throughout the stable range. The physical equation has no sign ambiguity
here since $(2-r)^2$ and $4\sqrt{(1-r)(1-gr)}$ are both positive.

Bisection gives strict endpoint signs even if a midpoint is the root.
Integer square roots round the speed bounds outward. For $\nu=1/4$,
$P=(r-4)((r-2)^2-4/3)$, hence $r=2-2/\sqrt3$ lies between
$237930646273230/2^{48}$ and $237930646273231/2^{48}$. Independently,
C compares integer polynomial values at the endpoints. Substituting
$r=t/(1+t)$ and clearing the denominator gives descending coefficient
signs $+,?,-,-$, with one sign change.

For unit incident pressure and time factor $e^{-i\omega t}$, each layer
is a triple $(Z,\cos\phi,\sin\phi)$ with positive impedance and rational
unit-circle phase. The Python solver works back from the load. Forward
checks enforce pressure and particle velocity continuity as well as
$\lvert R\rvert^2+(Z_1/Z_2)\lvert T\rvert^2=1$.

| $Z_1=4$, $Z_2=9$ | $R$ | $T$ | Reflected and transmitted flux |
|---|---:|---:|---:|
| Single interface | $5/13$ | $18/13$ | $25/169$, $144/169$ |
| Quarter wavelength, $Z_m=6$ | $0$ | $3i/2$ | $0$, $1$ |

A quarter wavelength gives $R=(Z_m^2-Z_1 Z_2)/(Z_m^2+Z_1 Z_2)$.
Changing the matched transmission phase can preserve flux and still fail
the boundary conditions.

## Locking and binary64

[The numerical contrasts](src/elasticerts/roundoff.py) separate a restricted
displacement space from floating-point error. For $\mu=1$ and
$\nu=1/2-10^{-9}$, $\lambda=499999999$. Computing it from the rounded
Poisson ratio gives an error of about $-13.61461$. The isotropic control
still passes binary64 Cholesky.

On the unit square, the divergence-free field $(x^2,-2xy)$ has bilinear
nodal interpolant $(x,-2xy)$. Its divergence $1-2x$ adds spurious energy
$\lambda/6$. In the span of that interpolant the elastic energy projection
has amplitude $3/(3+\lambda/6)=18/500000017$. This one-mode locking
example makes no claim about a full mesh or the staggered scheme.

| Stiffness example | Exact result | Unpivoted binary64 Cholesky |
|---|---|---|
| Cubic $(1+2^{-54},1,2)$ | Positive | Stops at zero |
| Cubic $(2,2+2^{-55},1)$ | Negative second minor | Accepts |
| Hexagonal $(500000001,499999999,499999999,499999998,1)$ | Third minor $-4$, pivot $-1/500000000$ | Accepts with pivot $2^{-26}$ |

The hexagonal tuple is ordered $C_{11},C_{12},C_{13},C_{33},C_{44}$.
All its entries are exactly representable. The outcome depends on the
specified subtraction order and binary64 square root.

## Discrete dynamics and limits

[The C API](csrc/virieux.h) advances homogeneous isotropic plane strain
on a periodic square mesh. The five contiguous signed 32-bit planes are
$v_x,v_y,\sigma_{xx},\sigma_{yy},\sigma_{xy}$ in row-major order.
Normal stresses sit at cell centers, velocities at faces and shear at
corners. Each step updates half-time velocities before full-time stresses.

The coefficients $a,b,c$ encode $\Delta t/(\rho h)$, $\lambda\Delta t/h$
and $\mu\Delta t/h$ in units of $1/256$. Set $k=b+2c$. With forward and
backward differences spanning one cell, the increments before floor
division by 256 are

```text
vx    a (Dx+ xx + Dy- xy)
vy    a (Dx- xy + Dy+ yy)
xx    k Dx- vx + b Dy- vy
yy    b Dx- vx + k Dy- vy
xy    c (Dy+ vx + Dx+ vy)
```

The uniform strict CFL check $2ak<256^2$ uses the maximum squared
staggered difference symbol $8/h^2$. It is conservative for odd grid
lengths. Rounding can accumulate drift. The CFL check alone gives no
guarantee against integer overflow. Every path checks field limits before
the rollout and after each substep. Discard the C output on a range error.

The Python certificate routines use arbitrary-precision rationals. [The native proof
checks](csrc/check.h) have explicit finite bounds on scaled entries,
denominators, layer counts and amplitudes. Unsupported inputs fail closed.
The C code checks the contracted matrix and minors given $C$, the
Rayleigh bracket given $\nu$, and scattering given amplitudes. Python
constructs the materials, LDL factors, Sturm chains and mode witnesses.

## Verification and performance

Each mode runs 39 unit tests, including 156 grid cases per supported path.
The mutation suite changes one arithmetic operator at a time in selected
Python formulas. It detected 190 of 190 changes. The corruption suite
rejected 9,299 distinct edits, including every individual scalar field
and 364 structural changes. These counts describe the tested edits only.
The native stress test checks 2,480 accepted rollouts and 1,520 expected
range rejections in both dispatched and scalar-only builds.

One single-threaded run on a 259 by 127 grid, 12 steps, gave the following
medians over five trials after warmup. The benchmark checks all output
values after each trial. Python includes list preparation and validation.
Native timing includes range checks and excludes buffer packing and reset.

| Path | Milliseconds | Relative to Python | Relative to scalar C |
|---|---:|---:|---:|
| Python | 361.362 | 1.00× | 0.009× |
| Scalar C | 3.280 | 110.17× | 1.00× |
| AVX2 | 0.501 | 720.66× | 6.54× |
| AVX-512F | 0.432 | 836.65× | 7.59× |

Peak process RSS was 44,252 KiB including the reference. Timings vary
with hardware and load. The benchmark writes timing data to standard
error and the deterministic comparison result to standard output.

[MIT license](LICENSE)
