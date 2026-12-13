# Exact chemical stoichiometry and balance certificates

This repository checks 58 reaction networks, 198 reaction columns and 157 rational
states. It separates conservation, stationarity, complex balance and detailed
balance. All algebraic tests use integers and reduced fractions. Two additional
records isolate floating-point drift.

## Run

Use Python 3.10 or later, Make, `sha256sum`, `cmp` and a C11 compiler with target
attributes, checked arithmetic, ASan and UBSan. The supplied build targets Linux.
There are no package downloads.

```sh
make check
```

The check sets `OMP_NUM_THREADS=1`, validates `SHA256SUMS`, regenerates data in
memory and compares every byte. It runs the Python scripts under `-I -B`,
`-I -O -B` and `-I -B -W error`, then exercises optimized and sanitized native
builds. `make bench` repeats the kernel timings. `make regen` rewrites the three
datasets and their hashes. `make clean` removes local outputs.

## Read a certificate

[networks.jsonl](data/networks.jsonl) and [certificates.jsonl](data/certificates.jsonl)
pair by line and `id`. Each reaction is `[source, target, k+, k-]` in the listed
species order. A zero reverse rate marks an irreversible step. The empty complex
has all counts zero. Rationals use canonical strings such as `"2/3"`.
The `states` array follows `probes`, with a constructed rational equilibrium
appended when available. `c` is the separate endpoint of extent `xi` from `c0`.

[generate.py](generate.py) uses rational RREF, graph searches and unimodular
integer operations. [verify.py](verify.py) imports no generator code. It uses
fraction-free Bareiss elimination, transitive closure and an independently
assembled kinetic matrix. It checks 59 named conservation laws, 14 feasible
fluxes and both kernel bases. The fixtures include Michaelis–Menten kinetics,
a futile phosphorylation cycle, the Brusselator, Lotka–Volterra, Schlögl,
combustion, reforming, nitrogen oxidation, isomerization rings and all 38
connected labeled simple graphs on four vertices with reversible edges.
Reservoir concentrations in open systems are absorbed into the rate constants.
The rates are mathematical examples.

### Conservation and deficiency

Let $N$ be the species-by-reaction matrix of target minus source. The complex
columns of $Y$ follow first occurrence, and $I$ is the oriented incidence matrix.
The verifier checks $N=YI$ entry by entry. The **rate** matrix $A_k$ is square
on complexes, with column sums zero. For monomials $\Psi(c)$ and net reaction
rates $J$, the independent kinetic identities are

$$A_k\Psi(c)=IJ,\qquad YA_k\Psi(c)=NJ.$$

Integer bases span both kernels over the rationals. The checker verifies
independence, zero residuals and dimensions $m-s$ and $r-s$ for $s=\mathrm{rank}(N)$.
For every extent $\xi$, $w^T(c_0+N\xi)-w^Tc_0=(w^TN)\xi=0$. Nonnegative
moiety vectors span the left kernel in these examples. Element counts also
come directly from the molecular formulas. Named fluxes satisfy $Nv=0$ with
nonnegative entries on irreversible steps. The signed kernel basis serves a
separate linear algebra purpose.

With $n$ complexes and $\ell$ linkage classes the checker computes

$$\delta=n-\ell-s=\mathrm{rank}(I)-s=\dim I(\ker N)\ge 0.$$

Of 51 deficiency-zero networks, 49 are weakly reversible. Each linkage class
in those 49 is strongly connected. The [deficiency-zero theorem](https://arxiv.org/abs/0803.3042)
gives one positive equilibrium per positive stoichiometric compatibility class,
and that equilibrium is complex balanced.

The constructive check takes positive principal cofactors of $-A_k$ within
each linkage class to obtain $t$ with $A_kt=0$. Append linkage indicators to
$Y^T$ to form $B$. Its rank is $s+\ell=n$. Solving $Bw=\log t$ gives log
concentrations and one log scale per class. The checker uses cofactors of a
nonsingular column minor to verify the equations raised to its absolute
determinant. All powers are rational. At deficiency zero, $Y$ is injective on
the image of $I$, so stationarity implies complex balance. A linkage class
that lacks strong connectivity cannot sustain a strictly positive balanced
flow, since a source component would have a net outflow.

For a positive complex-balanced point $a$, all such points satisfy
$\log(c/a)\in\ker N^T$ since their monomials differ by one factor per linkage
class. In a positive compatibility class, minimize
$\sum_i [c_i\log(c_i/a_i)-c_i+a_i]$ on its nonnegative closure. The function
is coercive and strictly convex. A boundary minimum is impossible because the
direction toward a positive point has derivative $-\infty$. The interior
minimum satisfies exactly that log condition, proving existence and uniqueness.

### Wegscheider products and rationality

For a reversible pair put $K_j=k_j^+/k_j^-$. Detailed balance is
$N^T\log c=\log K$. Hence a **positive real** solution exists exactly when
$K^v=1$ for every integer cycle $Nv=0$. The checked integer vectors span the
real kernel, so testing them suffices by orthogonality. A single failed product
contradicts $K^v=c^{Nv}=1$ at every positive point.
See [van der Schaft, Rao and Jayawardhana](https://arxiv.org/abs/1503.01996).

Rationality needs a separate test. For $0\rightleftharpoons 2X$ with rates
$(2,1)$ the kernel is trivial and $x^2=2$. Even a nontrivial cycle can have
this obstruction, as in `even-cycle`.

* The generator diagonalizes $UN^TV=D$ with unimodular $U,V$. Setting
  $\log c=V\log y$ gives $y_i^{d_i}=K^{U_i}$ on the nonzero diagonal.
  Free coordinates can equal one. A rational root requires perfect powers
  in both the reduced numerator and denominator.
* For 46 networks, `db.equilibrium` supplies a positive rational point.
  The checker substitutes it in every forward and reverse monomial.
* For three networks, `db.obstruction` gives $(u,d)$ with $d$ dividing
  every entry of $Nu$ but $K^u$ failing the rational power test.
  `db.real_power` gives $(h,c^h)$ and the checker verifies the raised
  equations directly. Three more networks violate a cycle product.
  The six networks containing irreversible steps have `db=null`.

### Steady current and entropy production

The driven rings represent a fixed ATP reservoir through the first forward
rate. For a ring of length $p$, this rate is $p+1$ and every other rate is
one. The cycle product $\Gamma$ is the exponential of the dimensionless
affinity $\log\Gamma$.

| Ring | $\Gamma$ | Steady concentrations | Total | Current per edge |
|---|---:|---|---:|---:|
| Triangle | 4 | (1, 3, 2) | 6 | 1 |
| Square | 5 | (1, 4, 3, 2) | 10 | 1 |

Incoming and outgoing fluxes cancel at each complex while every pair carries
positive net current. Appending the total constraint to the linear rate
matrix gives full column rank. Any other positive total scales both the
point and current by the same factor. The irreversible unit-rate triangle
also balances complexes at $(1,1,1)$.

For positive one-way fluxes $a,b$, the rational test
$(a-b)(a/b-1)=(a-b)^2/b$ has exactly the sign and zeros of
$(a-b)\log(a/b)$. Thus entropy production vanishes precisely at detailed
balance. On the two driven rings it equals $J_{\rm ss}\log\Gamma>0$.
The finite logarithmic test applies only to reversible networks.

The Schlögl example has $\delta=1$ and
$\dot x=6-11x+6x^2-x^3=-(x-1)(x-2)(x-3)$.
The three positive roots have slopes $-2,1,-2$. None balances complexes.

### Stiff rates

[drift.jsonl](data/drift.jsonl) records a step of length $1/(3\cdot10^9)$
from $(4,2,1)$ on a triangle with forward rates $(10^9,1,10^{-9})$
and reverse rates $(1,10^{-9},10^9)$. Exact total mass is 7 and the cycle
product is 1. [drift_verify.py](drift_verify.py) independently emulates
round-to-nearest, ties-to-even on the normal numbers used in the example.

| Precision | Stored mass error | Left-to-right sum error | Product error |
|---|---:|---:|---:|
| binary32 | $2^{-22}$ | $2^{-21}$ | $-2^{-24}$ |
| binary64 | $-2^{-51}$ | $-2^{-50}$ | $-2^{-53}$ |

## Native verifier

[native/engine.c](native/engine.c) dispatches by CPU capabilities. Every
available backend runs on the same batches. Signed 64-bit results, signs,
one-way fluxes and inactive lanes must agree bit for bit with a checked
scalar oracle. Per-function targets isolate AVX2 and AVX-512F instructions.
Narrow batches use signed 32-by-32 multiplication into 64 bits. Wide batches
combine three partial products using 32-bit halves. Preflight rejects any
out-of-range product or partial sum before kernel execution.

`build/engine --rows build/rows.txt` reads one tag, expected signed residual
and decimal integer operands per line. Each stream includes all four tags.

| Tag | Operands | Residual |
|---|---|---|
| L | Two signed 8-vectors | Moiety dotted with one column of $N$ |
| R | Two signed 8-vectors | One row of $N$ dotted with flux |
| M | Nonnegative weights, final and initial 8-vectors | Weighted change |
| J | Two groups of a positive rate and three nonnegative factors | Forward product minus reverse product |

Dot products use zero padding. Fluxes use unit padding and one common
denominator per pair. The native export covers 980 eligible rows. Cases
beyond the integer range or three concentration factors per side remain
in the exact Python checks. The C tests add 17,635 rows and the external
wide-integer tests add 8,228. Mutations cover certificate values, dependent
bases, drift records, corrupted lanes, malformed streams and overflow.

The benchmark reports the median of nine CPU-time samples in rotating order.
Each sample processes 2,097,152 cached rows in 256-row batches, equally split
among the four operations. Speedups compare kernels against scalar execution
with automatic vectorization disabled. Timing excludes generation, parsing
and range checks.

Licensed under [Apache-2.0](LICENSE).
