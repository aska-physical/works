# What does one code step change?

## The power test

**N0.** Fix a frequency and use power-normalised waves. Write $Y$ for the normalised admittance, $H=(Y+Y^\dagger)/2$, $A=I+Y$, $B=I-Y$. Passivity means $\|Su\|^2\le\|u\|^2$ for every incident vector $u$. This is a singular value test. A triangular matrix with zero diagonal and a single off-diagonal 2 already shows how an eigenvalue test can miss gain.

If $H\succeq0$ then $\|Av\|^2=\|v\|^2+2v^\dagger Hv+\|Yv\|^2\ge\|v\|^2$. Thus $A$ is invertible and $\|A^{-1}\|_2\le1$. Substituting $S=BA^{-1}$ gives

$$
I-S^\dagger S=A^{-\dagger}(A^\dagger A-B^\dagger B)A^{-1}
=2(I+Y^\dagger)^{-1}(Y+Y^\dagger)(I+Y)^{-1}.
$$

The quadratic terms cancel without commuting $Y$ through its adjoint. Congruence gives the equivalence in both directions wherever the inverse exists. If $H=0$, $S$ is unitary. For $Y=LL^\dagger+iK$ store a factor $\hat L$ and a Hermitian $\hat K$ and reconstruct $\hat L\hat L^\dagger+i\hat K$. Every finite choice passes in exact arithmetic. A subsequent rounding of the product, solve or scattering entries needs its own check. The calculation at one frequency says nothing by itself about broadband causality.

**N1.** `exact.py` also checks the identity at $L=(1,1/2)^T$ with $K$ having rows $(1/3,i)$ and $(-i,0)$. The Hermitian parts do not commute. Rounding $LL^\dagger$ entrywise on the INT4 grid gives rows $(1,4/7)$ and $(4/7,2/7)$ with determinant $-2/49$. Rounding $L$ first gives bottom-right entry $16/49$ and determinant zero.

### A two-port with analytically known singular values

With $X$ the exchange matrix and $Y=rI+ixX$,

$$
S=aI+ibX,\qquad (a,b)=\frac{(1-r^2-x^2,-2x)}{(1+r)^2+x^2}.
$$

The family is closed under componentwise rounding and $S^\dagger S=(a^2+b^2)I$. In particular the least eigenvalue of the stored slack is exactly $1-\hat a^2-\hat b^2$. For $r=0,x=3/8$, INT4 sends $(55,-48)/73$ to $(5,-5)/7$, giving $-1/49$. All four gains and the counts for two specified sweeps appear in the [results](README.md#where-passivity-fails). Frequencies of failure refer only to those grids.

We round real and imaginary components separately, nearest with even ties. INT4 and INT8 use the symmetric clipped grids $j/m$, $|j|\le m$, $m=7,127$. FP4 uses signed E2M1 magnitudes $0,1/2,1,3/2,2,3,4,6$ with parity given by the magnitude index starting at zero. FP16 uses 11 significant bits, minimum step $2^{-24}$ and finite saturation at 65504. All bin decisions use rationals.

### Where the error ordering changes

**N1.** Set $r=0$. The squared Frobenius error per port equals the squared Euclidean error in $(a,b)$. Compare two ways of storing two real numbers. One stores $r,x$ then forms $S$. The other projects the target onto the passive INT4 codebook $(m,n)/7$ with $m^2+n^2\le49$. This is a nearest feasible grid search in the specified family. It includes no continuous post-processing of the chosen code.

For $x\ge1$ the first method clips to $(0,-1)$. Both target coordinates are nonpositive, so reflecting into $m,n\le0$ suffices. Put $d=49-m^2-n^2$. Multiply the squared error of the clipped answer minus that of a candidate by $49(1+x^2)$. The result is

$$
P_{mn}(x)=(d-14m)x^2-28(7+n)x+d+14m.
$$

Each polynomial is convex and, excluding the clipped code itself, negative at 1. The verifier enumerates this quadrant. Every other code except $(-1,-6)$ still has negative gap at $7/6$, hence throughout the interval. That exception gives $26x^2-28x-2$, positive precisely above $x_*=(7+\sqrt{62})/13$ on this half-line. Thus the clipped answer ties the optimum through $x_*$ and loses everywhere above it.

At 16 the target is $(-255,-32)/257$. Naive storage gives $(-1,-1/7)$, which is active. The nearest feasible code $(-1,0)$ gives squared error $4/257$ against $450/257$ through admittance. At $1/7$ the admittance is represented exactly and the best scattering code incurs $13/1225$. Changing the scale or allowing a shared exponent changes this comparison.

Large admittance corresponds to small impedance in this family. An open circuit has small admittance. The pole $Y=-I$ is inaccessible from the passive domain by the bound on $A^{-1}$. As a separate **active** control, $Y=-63I/64$ gives $S=127I$ and rounds to the pole on INT4. Even for two passive inputs, the resolvent identity gives $\|S(Y)-S(Z)\|_2\le2\|Y-Z\|_2$. The large passive error comes from clipping.

## Exceptional points

**N0.** Parity reverses the order of the sites and time reversal conjugates entries. The dimer

$$
H=\begin{pmatrix}i\gamma&\kappa\\\kappa&-i\gamma\end{pmatrix}
\quad\text{has}\quad H^2=(\kappa^2-\gamma^2)I .
$$

Take nonnegative parameters and $\kappa>0$. At $\gamma=\kappa$ the nonzero square-zero matrix has one Jordan block. Lowering $\gamma$ by $\varepsilon$ moves the eigenvalues from zero to $\pm\sqrt{2\kappa\varepsilon-\varepsilon^2}$. The distance between the branches is twice their magnitude. Increasing $\kappa$ instead gives the plus sign on $\varepsilon^2$. Both scale as $\varepsilon^{1/2}$ for small positive steps. At the Hermitian degeneracy $H(0,0)$ the path $H(0,\varepsilon)$ gives $\pm\varepsilon$. Following the exceptional line gives no splitting at all.

### A trimer and three directions

**N1.** Let $j=1+i$ and take

$$
A(g)=\begin{pmatrix}ig&j&0\\\bar j&0&j\\0&\bar j&-ig\end{pmatrix},
\qquad A=A(2),\qquad C=(A^2)^\dagger/64 .
$$

The phases on this open chain give rational complex entries for coupling magnitude $\sqrt2$. Both $A$ and $C$ have the stated parity-time symmetry. Since $A^3=0$ and $A^2\ne0$, $A$ has one length-three chain and $C$ has rank one. Here are the exact characteristic polynomials.

| Operator | $\det(\lambda I-H)$ |
|---|---|
| $A+\varepsilon C$ | $\lambda^3-\varepsilon$ |
| $A+\varepsilon E_{22}$, real central detuning | $\lambda^3-\varepsilon\lambda^2-4\varepsilon$ |
| $A(2-\varepsilon)$ | $\lambda(\lambda^2-4\varepsilon+\varepsilon^2)$ |

The first row isolates the cube root with a coordinated perturbation. For the second, write $\varepsilon=t^3,\ \lambda=tz$. Then $z^3-4-t^2z^2=0$ has three simple limiting roots, so a single-site shift also gives order $\varepsilon^{1/3}$. The third retains a zero root and a square-root pair. The step in the first row multiplies a fixed matrix with $\|C\|_2=1/8$. The table compares exponents, with no claim of equal physical calibration.

The verifier computes determinants by permutations. For size $n$ the polynomials have degree at most $n$ in each variable separately. The Cartesian product of $n+1$ distinct spectral nodes and five distinct step sizes more than suffices to certify the identities by interpolation. The exact objects in $\mathbb Q[i]$ are the matrices and polynomial coefficients. The roots can lie in algebraic extensions. The [branch table](README.md#a-small-change-at-a-defective-resonance) uses one full step as a sensitivity probe, separate from actual rounding residuals.

### Which side did the DAC select?

**N1.** Hold $\kappa=1/3$ or $2/3$ fixed and round only $\gamma$ to the nearest of $m=2^b$ codes $0,1/m,\ldots,(m-1)/m$. For each threshold take $\gamma=\kappa+j/65536$, $-2048\le j\le2048$. Count a strict reversal only if $(\kappa-\gamma)(\kappa-\hat\gamma)<0$. The centre sample is excluded from the count.

For these even bit widths $m\equiv1\pmod3$. At $1/3$ the closest code lies $1/(3m)$ below threshold. Points less than $1/(6m)$ above threshold cross from broken (imaginary pair) to unbroken (real pair). At $2/3$ the direction reverses. Neither endpoint of the open reversal interval away from the centre falls on a sample, so each count is $\lfloor65536/(6m)\rfloor$. Applying the same monotone quantiser to both parameters could collapse an ordering to equality but could never strictly reverse it.

### Power before the spectrum tells the whole story

For $\omega^2=\kappa^2-\gamma^2>0$,

$$
U(t)=e^{-iHt}=\cos(\omega t)I-iH f(t),\qquad f(t)=\sin(\omega t)/\omega.
$$

Continue with $f=t$ at the EP and $\sinh(|\omega|t)/|\omega|$ on the broken side, replacing cosine by its hyperbolic continuation. The Gram determinant is 1 and its trace is $2+4\gamma^2 f^2$. Put $z=|\gamma f|$. The larger root gives the exact optimal power

$$
\|U(t)\|_2^2=(\sqrt{1+z^2}+z)^2 .
$$

On the unbroken side the first maximum occurs at $\pi/(2\omega)$ and equals $(\kappa+\gamma)/(\kappa-\gamma)$. For the rounded centre at $1/3$ this is $2m-1$. The verifier checks the two Gram roots at that peak directly from $H^\dagger H/\omega^2$. There is no finite global peak at either exceptional point. At time $3/4$ the dimer with unit parameters has Gram roots $4,1/4$. The trimer propagator $I-itA-t^2A^2/2$ has Gram roots $16,1,1/16$. These powers optimise over input vectors at the specified time.

## Unitary meshes

**N0.** Use one Mach–Zehnder interferometer per adjacent two-mode transformation,

$$
T(\theta,\phi)=R(\theta)\operatorname{diag}(e^{i\phi},1),\qquad
R(\theta)=\begin{pmatrix}\cos\theta&-\sin\theta\\\sin\theta&\cos\theta\end{pmatrix}.
$$

The control variable here is the mixing angle itself. Converting a heater's differential phase to that angle needs the device's transfer function. We use the triangular and rectangular constructions described by [Clements et al.](https://arxiv.org/abs/1603.08788), with a separate final bank of $N$ phases.

### How the same target goes through both layouts

Left multiplication zeros the lower member of a column pair $(x,y)$ using $\theta=\operatorname{atan2}(|y|,|x|)$ and $\phi=\arg(-y\bar x)$. Right multiplication by $T^\dagger$ zeros the left member of a row pair with $\theta=\operatorname{atan2}(|x|,|y|)$ and $\phi=\arg(x\bar y)$. A vanishing product allows an arbitrary phase.

Reck eliminates columns from the bottom up. Clements alternates right and left eliminations on successive diagonals starting at the lower left. Each leaves a triangular unitary, hence a diagonal. For $D=\operatorname{diag}(a,b)$ on the affected pair, direct multiplication gives

$$
T^\dagger D=\operatorname{diag}(-be^{-i\phi},b)\,T(\theta,\arg(-a/b)).
$$

This moves all remaining phases to the output. Assign each gate the earliest layer free on both rails, preserving the order on each rail. Both layouts contain $M=N(N-1)/2$ gates. In the sizes tested the triangular layers grow by one pair every other layer and shrink symmetrically, spanning $2N-3$ layers. The rectangle alternates $N/2$ and $N/2-1$ pairs over $N$ layers. The final phase bank adds one common layer if counted. The script checks depth, count, disjointness and ideal reconstruction for every programme, and checks every lossless output for unitarity. The tolerance for each matrix comparison is $10^{-12}$ in Frobenius norm.

### How errors add

Let $U=G_L\cdots G_1$ with unitary layers, $P_l=G_l\cdots G_1$, $P_0=I$, and let $dG_l$ denote a directional derivative. Differentiating the product gives the exact first variation

$$
U^\dagger dU=\sum_l B_l,\qquad
B_l=P_{l-1}^\dagger G_l^\dagger dG_l P_{l-1}.
$$

Each $B_l$ is skew-Hermitian by differentiating unitarity. With the real Frobenius inner product the squared norm is

$$
\|dU\|_F^2=\sum_l\|B_l\|_F^2+
2\sum_{k<l}\operatorname{Re}\operatorname{tr}(B_k^\dagger B_l)
\le L\sum_l\|dG_l\|_F^2 .
$$

Disjoint blocks within a layer are orthogonal. The two local derivatives of $T$ are orthogonal with squared lengths 2 and 1, so the diagonal sum is $\sum_{\rm gates}(2\,d\theta^2+d\phi^2)+\sum_{\rm bank}d\alpha^2$. A depth-$D$ mesh without bank error has $L=D$. With bank error use $L=D+1$, or add the bank norm separately. Equal transported directions can attain quadratic growth in squared error for equal layer norms. For **finite** errors a telescoping difference between two unitary products gives $\|\hat U-U\|_F\le\sum_l\|\hat G_l-G_l\|_F$. The derivative formula alone would omit higher orders.

Condition on the ideal programme. Independent centred errors kill all cross terms in expectation. Equal control variance $\sigma^2$ gives the same leading squared relative Frobenius error $\sigma^2(3M+N)/N$ for both layouts. For a unitary output the infidelity is $1-|\operatorname{tr}(U^\dagger\hat U)|^2/N^2$. Orthogonally projecting off the complex line through $U$ gives its quadratic term

$$
\frac{\|dU\|_F^2}{N}-\frac{|\operatorname{tr}(U^\dagger dU)|^2}{N^2}.
$$

The trace of a transported phase generator is $i$, that of a rotation generator zero. Thus the expected quadratic term is $\sigma^2[(3M+N)/N-(M+N)/N^2]$. At 16 modes and 8 bits with $\sigma^2=(2\pi/256)^2/12$, this predicts $F=0.034347$ and infidelity 0.001153. Equality of these leading expectations does not require the finite samples to coincide. Deterministic DAC errors need not be independent or centred.

### Exact phase controls

**N1.** The three-rail witness uses successive pairs 12, 23, 12 with cosine-sine pairs $(3,4)/5,(4,3)/5,(3,4)/5$ and phases $(5+12i)/13,(5-12i)/13,i$. Across all 64 choices of six unit signs the squared derivative norm ranges from $1123/325$ to $4727/325$ with exact mean 9. This checks cancellation of the cross terms with overlapping paths.

For a second witness put $q=(1599+80i)/1601=e^{i\delta}$ and apply $D$ copies of $R(\delta)$ to the same two rails. Relative squared error from identity is $2(1-\operatorname{Re}q^D)$ and infidelity is $(\operatorname{Im}q^D)^2$. Independent fair signs on the same angle replace the mean relative squared error by $2(1-(\operatorname{Re}q)^D)$. The first error is at most $2D^2(1-\operatorname{Re}q)$ by telescoping, the second at most $2D(1-\operatorname{Re}q)$ by the geometric sum. At depths 16 and 29 the coherent errors are .606348 and 1.758395, against independent means .039603 and .071202. These are repeated rotations on a path. The full meshes mix paths.

### Matched experiments

**N1.** For each $N$ and $s=0,\ldots,23$, seed $10000N+s$ supplies independent complex Gaussian entries. Two passes of sequential orthogonalisation with positive normalisation give the rows of $V$. In exact arithmetic spherical symmetry at each conditional step gives Haar measure. The symmetric unitary $V^T V$ and its Haar null $V$ share this draw. Each target is identical across layouts. Random control streams start at the target seed plus $1000b$ and follow layer order. Sharing a stream pairs draws by position in the programme, without claiming a physical match between individual heaters.

All controls, including the phase bank, use step $h=2\pi/2^b$ with full-circle wrapping. The conditions are as follows.

- **DAC** rounds each angle to the nearest multiple of $h$.
- **Thermal** adds a positive shift to the rounded $\phi$ of each gate. With wrapped rounded drives, gate $j$ has heat $w_j=(\theta_j+\phi_j)/(4\pi)$. Its neighbours in the same layer contribute $h(w_{j-2}+w_{j+2})/2$, with absent neighbours contributing zero. This is a residual bias specified in code steps. It shrinks with $h$. The **signed** control keeps every magnitude and chooses independent signs.
- **Dither** adds an independent uniform offset in $[-h/2,h/2)$ before rounding and subtracts it afterwards. This assumes an accurately adjustable phase reference. **Independent** adds a uniform error on the same interval directly to each ideal control. The two have the same continuous error law under ideal subtractive dither.
- **Loss** transmits field amplitude .97 through both active rails of each cell and 1 on bypasses. The bank is lossless. We test ideal settings and rounded settings separately. Equal attenuation on every rail of a layer would only multiply the entire output by a scalar. Here the distribution of active paths matters.

### Readout and results

Synthesis uses binary floating point. For reproducible statistics, round each real and imaginary matrix component to the nearest multiple of $1/Q$, $Q=2^{24}$. Write $A,B$ for target and output as Gaussian integers in these units. For each trial compute exactly

$$
E=\|A-B\|_F^2,\quad P=\|B\|_F^2,\quad Z=\|A\|_F^2 P,\quad
J=Z-|\operatorname{tr}(A^\dagger B)|^2 .
$$

[The JSON](mesh.json) gives $F=\sqrt{\sum E/(24NQ^2)}$, mean and sample standard deviation of $J/Z$, mean power $\sum P/(24NQ^2)$, then integer totals of $E,P,J,Z$ in that order. The final two totals also give the exact power-weighted comparison $\sum J/\sum Z$ with weights $Z$. The displayed arithmetic mean uses the 24 individual ratios. Infidelity measures shape and ignores global phase. It can hide severe common attenuation. The readout grid can shift the reported unit power slightly. Exact readout arithmetic gives no exactness guarantee for the preceding floating-point factorisation.

The uniform DAC results for the Haar targets follow, in **Reck / Clements** order. The last column counts lower Clements infidelity out of 24 paired runs.

| Modes | Bits | $F$ | Mean infidelity | Pairs |
|---:|---:|---:|---:|---:|
| 4 | 4 | .276275 / .274572 | .0644526 / .0636388 | 12 |
| 4 | 6 | .068903 / .062472 | .0041553 / .0035416 | 14 |
| 4 | 8 | .017277 / .016971 | .0002686 / .0002305 | 18 |
| 4 | 10 | .004162 / .004201 | .00001526 / .00001515 | 14 |
| 8 | 4 | .389190 / .382317 | .138753 / .135956 | 11 |
| 8 | 6 | .098074 / .095679 | .0089595 / .0086058 | 14 |
| 8 | 8 | .024169 / .023076 | .0005519 / .0005096 | 13 |
| 8 | 10 | .006005 / .006032 | .00003341 / .00003475 | 11 |
| 16 | 4 | .529179 / .532911 | .256743 / .259030 | 10 |
| 16 | 6 | .137762 / .137463 | .0186083 / .0182621 | 13 |
| 16 | 8 | .034574 / .034335 | .0011727 / .0011468 | 13 |
| 16 | 10 | .008674 / .008448 | .00007244 / .00007039 | 13 |

At 16 modes and 8 bits the reciprocal targets give mean infidelity .001241 / .001158 for ordinary rounding, .002049 / .001940 with heater bias, .001179 / .001196 with dither and .031177 / .002565 with rounding and loss. The apparent advantage changes sign under dither. On the Haar panel the ordinary rounding gap of .000026 is small beside sample deviations .000103 / .000137. With rounding and loss the gap is .028056 and the deviations .002348 / .000237. These are descriptive comparisons across a finite panel.

## Why does the same step behave so differently?

BEDROCK_MARKER: YES

**Why can passive storage create power?** At a unitary $S$, an entry error $E$ changes the slack by $-S^\dagger E-E^\dagger S-E^\dagger E$. Why can even a tangent step fail? Its linear term vanishes, leaving negative curvature in the slack along any direction on which $E$ acts. The operator ball $\|S\|_2\le1$ is the power constraint. In the reciprocal symmetric subspace this is the closed Siegel disk. A unitary path supplies the second-order correction that a straight step omits. The conductance factor encodes the underlying nonnegative dissipated power before changing coordinates.

**Why can an arbitrarily small control step move a resonance much further?** A simple root responds through the derivative of its polynomial. Why does that calculation fail at coalescence? In a single defective chain the local equation can start with $\lambda^n-c\varepsilon$ because one perturbation closes the chain. For $c\ne0$, scaling by $\varepsilon^{1/n}$ leaves simple nonzero roots. This is the source of the Puiseux branches. If the perturbation has no such matrix element, another balance decides the exponent. The trimer shows both possibilities. The [Jordan-chain analysis of third-order exceptional points](https://arxiv.org/abs/1110.1489) gives background on this distinction.

**Why can equal component counts give different errors?** Fields add with phase. Why should depth matter if propagation conserves norm? Propagation preserves each individual error length while rotating it relative to all the others. Correlation keeps the inner products in the sum, independent signs average them away. Unequal attenuation further changes which paths carry amplitude. At the level of the field, power is quadratic in a sum of complex amplitudes.

### What would change the design decision?

Measure the dynamic range of the port data and the residual after rescaling before choosing a storage domain. For a resonator, measure which combination of entries the DAC actually moves and the time available to observe the peak. For a mesh, repeat the paired comparison using a measured heater response matrix and separate cell and bypass losses. Those measurements could change all three choices without changing any of the identities above.
