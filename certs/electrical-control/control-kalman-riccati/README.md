# Discrete Kalman filtering and Riccati certificates

A covariance update can have two positive diagonal entries, stay exactly symmetric and still acquire a negative eigenvalue. The binary32 and binary64 examples here reproduce that failure. On the same inputs the Joseph update stays symmetric and positive definite. Over the rationals the two updates agree exactly.

## Reproduce the checks

```sh
make check
```

Use Python 3.10 or later, a POSIX shell, Make, `sha256sum`, `cmp` and a C11 compiler with the target attributes and sanitizer flags in the [Makefile](Makefile). Python uses only the standard library. The check sets `OMP_NUM_THREADS=1`, verifies [SHA256SUMS](SHA256SUMS), regenerates every dataset into `build/` and compares the bytes. Generation and verification both run under `python3 -I -B`, `python3 -I -O -B` and `python3 -I -B -W error`.

Generators and verifiers share no project code. Each reads or writes canonical JSON Lines. Rational entries are reduced fraction strings. The native file contains decimal integers. The tests change each scalar in the four mathematical datasets separately and check that verification fails even when the file hashes are bypassed.

| Dataset | Records | Independent check |
| --- | ---: | --- |
| [filter](data/filter.jsonl) | 20 | Cofactors, precision, principal minors and gain optimality |
| [rts](data/rts.jsonl) | 3 | 18 means and covariance blocks from joint normal equations |
| [float](data/float.jsonl) | 4 | Integer rounding and exact signs of dyadic determinants |
| [control](data/control.jsonl) | 11 | 8 Riccati fixed points, 8 observers, 6 mode obstructions |
| [native](data/native.jsonl) | 512 | 16,896 signed 64-bit outputs per available engine |

`make bench` repeats the native benchmark. `make sanitize` runs the C verifier and malformed-input tests with address and undefined-behaviour sanitizers. To reproduce the tracked files after editing a generator, run `make regenerate`, review the diff, then run `make seal` and `make check`. The manifest covers the source, documentation, licence and datasets.

## Measurement update

Write $P$ for the prior covariance, $H$ for the sensor and $R$ for the noise covariance. Both $P$ and $R$ are positive definite. Set $S=HPH^\top+R$, $K=PH^\top S^{-1}$ and $M=I-KH$. The [verifier](verify_filter.py) checks $KS=PH^\top$ and the identities

$$
P^+ = MP = P-PH^\top S^{-1}HP = MPM^\top+KRK^\top,
\qquad (P^+)^{-1}=P^{-1}+H^\top R^{-1}H.
$$

Every residual must vanish in $\mathbb Q$. Symmetry and positive leading principal minors establish positive definiteness. For the possibly singular difference $P-P^+=KSK^\top$, the verifier checks **all** principal minors. The trace decrease is strict exactly when $H\ne0$.

Let $J(G)$ denote the Joseph covariance at gain $G$. The linear terms in $J(K+D)$ vanish because $MPH^\top=KR$. The quadratic coefficient is $S$, so for every perturbation $D$,

$$
J(K+D)-J(K)=DSD^\top\succeq0.
$$

Each nonzero row of $D$ contributes a strictly positive term to the trace. Checking the coefficients proves the statement for arbitrary gains. The data also include explicit perturbations, a zero sensor and linearly dependent sensor rows.

## Four floating-point failures

All four priors have diagonal $p$ and off-diagonal $1$. The scalar noise variance is $10^{-8}$ for binary32 and $10^{-12}$ for binary64. The table gives rounded displays of determinants computed **exactly** from the resulting bit patterns.

| Format | $p$ | $H$ | Naive determinant | Joseph determinant | Naive failure |
| --- | ---: | --- | ---: | ---: | --- |
| binary32 | 10 | $(2049/2048,0)$ | −1.1802e−5 | 9.8905e−8 | Asymmetric, negative variance |
| binary32 | 2 | $(1,2)$ | −6.3862e−8 | 1.2772e−8 | Symmetric indefinite |
| binary64 | 100000 | $(2097153/2097152,0)$ | −2.2204e−6 | 1.0000e−7 | Asymmetric, negative variance |
| binary64 | 2 | $(30,72)$ | −3.1998e−17 | 2.0435e−16 | Symmetric indefinite |

The evaluation order is $C=PH^\top$, $S=HC+R$, $K_i=C_i/S$, $M=I-KH$, $N=MP$, then $NM^\top+(KR)K^\top$. Each product, addition, subtraction and division rounds separately to nearest with ties to even. In every example the rounded sum for $S$ loses $R$. In the asymmetric pair the computed $K_1H_1$ is one unit in the last place above one.

The [generator](generate_float.py) packs floating-point values after each operation. The [replay](verify_float.py) uses integer division and remainders, checks the hexadecimal words at every saved stage and verifies the exact posterior for both nominal and represented inputs. The replay covers normal numbers and zero. No symmetrisation or diagonal correction is applied. These four outcomes give no universal floating-point guarantee for Joseph evaluation.

## Smoothing

The trajectories track position and velocity, motion with constant acceleration, and two coupled oscillators. Prediction propagates the filtered mean by $A$ and its covariance by $F\mapsto AFA^\top+Q$. With $F_k=P_{k|k}$, $U_k=P_{k|k-1}$ and $T_k=P_{k|N}$, the Rauch–Tung–Striebel recursion satisfies

$$
C_k U_{k+1}=F_k A^\top,\qquad
F_k-T_k=C_k(U_{k+1}-T_{k+1})C_k^\top,\qquad T_N=F_N.
$$

At every step the verifier checks $0\prec T_k\preceq F_k\preceq U_k$. All 15 nonterminal steps have a strict trace reduction. An independent calculation assembles the precision of the full state sequence from the initial prior, transitions, process noise and measurements. An exact $LDL^\top$ factorisation recovers the joint covariance. Its diagonal blocks match every smoothed covariance and the smoothed means solve the joint normal equations.

## Regulation and observation

The single-input plants include sampled double and triple integrators and a unit-frequency oscillator stepped by the implicit midpoint rule. Each uses sample intervals $1/2$ and $1$. The [generator](generate_control.py) chooses costs that admit a rational solution. On the reachable core, let $v_i=A^{-i}B$ and $X=\sum_{i=1}^n(n+1-i)v_i v_i^\top/((n+1)R)$. Set $P=X^{-1}$ and $Q=P-A^\top(X+BB^\top/R)^{-1}A$. The resulting fixed points certify these costs. A general Riccati solution can be irrational.

For $x'=Ax+Bu$, let $h=R+B^\top PB$ and $hK=B^\top PA$. The [control verifier](verify_control.py) checks $P,Q\succ0$, $R>0$, the cleared discrete algebraic Riccati equation $P=Q+A^\top PA-hK^\top K$ and every coefficient of the Bellman identity

$$
x^\top Qx+Ru^2+(x')^\top Px'-x^\top Px=h(u+Kx)^2.
$$

The unique minimiser is $u=-Kx$. Schur stability makes its terminal cost tend to zero. Since $Q\succ0$, any finite-cost trajectory also tends to zero. Summing the identity gives the infinite-horizon optimum $x_0^\top Px_0$.

For each feedback or observer matrix $F=A-BK$ or $F=A-LC$, the stored integers are the primitive coefficients, in ascending powers, of

$$
\det((1+s)I-(1-s)F)=\sum_j c_j s^j
$$

up to a positive scale. The verifier expands the determinant by columns. Under $s=(\lambda-1)/(\lambda+1)$ the open unit disk maps to the open left half-plane. Positive coefficients exclude the boundary at $\lambda=-1$ and suffice in degree two. Degree three also requires $c_1c_2>c_0c_3$.

Ranks come from minors of $[B,AB,\ldots,A^{n-1}B]$ and its dual for $(A^\top,C^\top)$. A hidden unforced mode at $2/3$ lowers both ranks and still decays. At $5/4$ and $1$, the certificates exhibit nonzero left or right eigenvectors. If $w^\top B=0$, the left eigenvalue survives every state feedback. If $Cv=0$, the right eigenvalue survives every observer injection. The unobserved unstable mode blocks estimation from the output even when full-state feedback can stabilise the plant.

## Integer kernels and timings

Each compact native row is `[n,d,P,H,K,R,A,Q,x,z,J,L,v,G]` with matrices and vectors flattened inline in row-major order. All matrices are $n\times n$. For gain $K/d$ the four outputs are

$$
\begin{aligned}
M &= dI-KH, & J &= MPM^\top+KRK^\top,\\
L &= APA^\top+Q, & v &= z-Hx,\\
G &= \sum_{t=0}^{n-1}(HA^t)^\top(HA^t).
\end{aligned}
$$

$J/d^2$ is the Joseph covariance. The integer tests include arbitrary gains, rank-one priors, an optimal gain and a zero sensor. The parser bounds $1\le d\le512$, entries of $P,H,K,R,Q$ by $512$ in magnitude, $A$ by $8$ and $x,z$ by $2^{40}$. The [kernels](native/kernels.c) give bounds for all partial sums. The [SIMD code](native/simd.h) combines 32-bit partial products for wide multiplication. It needs no AVX-512DQ instructions.

The executable always checks the scalar implementation. On x86 it uses runtime CPU feature detection to run every supported AVX2 and AVX-512F path. A packet contains eight filters. Each engine compares every output bit to the independent integer reference, then injects one rotating bit fault per word. With all three engines this checks 50,688 faults. A separate harness corrupts the input grammar, numerical fields and expected outputs.

Timings cover the four kernels together on 256 filters per dimension. Each reported median uses seven samples of 512 passes, rotating the engine order. Warmup, parsing and result comparisons fall outside the timed intervals. Speedup divides the scalar median by the engine median. Automatic vectorisation is disabled. Timings depend on the machine and load.

[Apache-2.0 licence](LICENSE)
