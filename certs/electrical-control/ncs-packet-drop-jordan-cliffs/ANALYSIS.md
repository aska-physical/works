# Which quantity should the receiver preserve?

If the receiver can only intervene on a fraction $q$ of the steps, it can compensate for the lost interventions in the mean by multiplying each surviving one by $1/q$. Its contribution to a squared amplitude then carries a factor $q/q^2$. This is already sufficient to separate the two stability tests. The more interesting question is what the same correction does to energy that has moved into a different coordinate before the next packet arrives.

## One packet, two operators

**N0.** Write $A=F+s\xi K$, $G=F+sK$, $q=1-p>0$, with the same Bernoulli draw for every component. Future draws are independent of the initial state and the past. Assume a finite initial second moment. Conditioning on $x_t$ gives the mean step $D=F+qsK$ and the raw second-moment step on $P_t=\mathbb E[x_tx_t^\dagger]$,

$$\mathcal L(P)=pFPF^\dagger+qGPG^\dagger=DPD^\dagger+pqs^2KPK^\dagger.$$

Row stacking sends $AP A^\dagger$ to $(A\otimes\bar A)\operatorname{vec}_r P$, by multiplying entries $A_{ij}\bar A_{k\ell}$ against $P_{j\ell}$. Consequently

$$M_2=p(F\otimes\bar F)+q(G\otimes\bar G),\qquad
\mathbb E\|x_t\|^2=\operatorname{tr}\mathcal L^t(P_0).$$

Mean decay for all initial states is equivalent to $\rho(D)<1$. Mean-square decay for all initial states is equivalent to $\rho(M_2)<1$. Indeed, powers of a finite matrix decay precisely inside the unit disk. Conversely trace decay on every input of rank one gives entrywise decay by positivity, and those inputs span the matrix space over the complex numbers by polarisation. For real data, cross moments of two trajectories using the same packets decay by Cauchy–Schwarz, which also covers the skew part. A radius greater than one need not imply growth on every initial vector.

For $H\succ0$ write $\mathcal L^*(H)=pF^\dagger HF+qG^\dagger HG$. The infimum of $c>0$ with $\mathcal L^*(H)\preceq cH$ for some such $H$ equals the radius. Iterating the inequality bounds the energy in the $H$ norm, hence bounds the radius by $c$ using the same spanning argument. Conversely for any larger $c$ the convergent sum $H=\sum_{j\ge0}(\mathcal L^*/c)^j(I)$ gives $\mathcal L^*(H)=c(H-I)$. In particular strict stability is equivalent to a strict quadratic Lyapunov inequality. An infimum over metrics can fail to be attained at a defective pole.

## The exact gain and its limits

**N1.** Suppose $F,K$ are upper triangular in one basis. Conjugating the step by a change of basis $S$ induces a similarity by $S\otimes\bar S$ on the lift. The lift is triangular there. Diagonal entry $(i,j)$ is

$$p f_i\bar f_j+q(f_i+sk_i)\overline{(f_j+sk_j)}.$$

Cauchy–Schwarz bounds its modulus by $\sqrt{r_i r_j}$ with $r_i=p|f_i|^2+q|f_i+sk_i|^2$. Equality holds on the diagonal pairs $i=j$. Thus $\rho(M_2)=\max_i r_i$ and any strictly upper triangular changes preserving that basis shift it by **zero**. Commutation is sufficient over the complex field but unnecessary. Separately sorting two spectra cannot recover their pairing.

Under unbiased reception $s_u=1/q$ the mean step is $F+K$. For each pair with margin $b_i=1-|f_i+k_i|^2>0$ we have $r_i=1-b_i+(p/q)|k_i|^2$. Solving $r_i<1$ yields $p<b_i/(b_i+|k_i|^2)$. A zero correction imposes no further limit. A nonpositive margin precludes strict decay even at zero loss. For a stable nominal step and a finite ceiling below one, equality is marginal and every larger $p<1$ gives strict second-moment instability while the mean still decays.

For one mode put $u=\operatorname{Re}(\bar f k)$, $v=|k|^2$. If $v>0$,

$$r(s)=|f|^2-q u^2/v+qv(s+u/v)^2.$$

The optimum on $s\ge0$ is $\max(0,-u/v)$. For $u\ge0$ only the infimum is available under strict $s>0$. Every gain ties if $v=0$. The interior optimum is independent of $p$ because a missed packet contributes a fixed cost. It is smaller than $s_u$ precisely when $0<-qu<v$. The exact penalty then is $qv(s_u-s^*)^2$. Penalising variance alone drops the mean term and changes the problem.

**One common gain.** Minimise the convex upper envelope $R(s)=\max_i (|f_i|^2+2qu_i s+qv_i s^2)$. This simultaneously minimises the Lyapunov infimum above. In a common diagonal basis the Euclidean metric in those coordinates attains the bound. For triangular systems apply the infimum result. No scalar envelope formula is assumed outside the common triangular case.

At an interior minimum the smallest active derivative is nonpositive and the largest nonnegative. They are the left and right derivatives, so this condition is also sufficient. At zero only the right derivative matters. Test zero, the nonnegative vertices and all nonnegative real pairwise intersections. If there is a flat interval its left endpoint is zero or an intersection. If every mode is constant all gains tie. Otherwise the envelope grows at infinity, so this list contains a minimiser. Under the strict constraint discard a zero-only optimum, or use any positive point in an optimal flat interval. A cap adds its endpoint to the list.

For rational coefficients, candidates have form $a+b\sqrt d$ with rational $a,b,d$ and $d\ge0$. Evaluating every curve and derivative at the same candidate needs just that one radical. To determine a sign when the two terms oppose, compare $a^2$ with $b^2d$ and retain the sign of the larger term. This proves the active test used by `minimax` without comparing unrelated radicals numerically. At $p=1/2$ the irrational example in the README solves $192s^2-164s+19=0$. Only the larger root brackets zero with the active slopes.

If every mode has nonzero correction, the envelope is strongly convex with modulus $2q\min_i v_i$. A positive left derivative at $s_u$ puts the constrained minimum strictly to its left and gives strict improvement. This derivative test still detects strict improvement by moving left with constant modes present. As $p$ varies, the intercepts need not agree, so the active pair and its crossing can move. In the second scalar example the lost step has squared modulus $25/16$. At half loss the fixed correction gives $17/16$ and the optimum requires **more** than unbiased compensation.

## A return path through the other coordinate

**N1.** Keep the two diagonal pairs $(1/2,0),(1/2,-1/2)$. Set $F=I/2+e_1e_2^T$, $K=uw^T$, $u=e_2$, $w=(3/8,-1/2)^T$. The first column of $FK - KF$ is $(3/8,0)^T$. The only eigenline of $F$ is not invariant under $K$. Two is the smallest possible dimension. Removing the shear from $F$ restores a common lower triangular basis and gives the predicted ceiling $4/5$.

For unbiased gain let $A=F+K$ and $z=p/q$. Its mean poles are $(1\pm\sqrt7)/4$, strictly inside the unit circle. Now

$$\mathcal L(P)=APA^T+z\,uu^T(w^TPw),\quad
W=\sum_{j\ge0}A^juu^T(A^T)^j=
\begin{pmatrix}320/99&32/33\\32/33&16/11\end{pmatrix}.$$

Substitution gives $W-AWA^T=uu^T$, $W\succ0$, $H=w^TWw=5/11$. Hence $W-\mathcal L(W)=(1-zH)uu^T$. Below $zH=1$ the two-step difference is positive definite since $u,Au$ span the plane. The two-step map contracts the order interval $[-W,W]$ strictly, hence the radius is below one. At equality $W$ is fixed and the same interval is invariant, so the radius is exactly one. Above equality the matrix determinant lemma gives

$$\det(I-M_2)=\det(I-A\otimes A)(1-zH)=\frac{1089}{4096}(1-zH)<0.$$

The characteristic polynomial is positive sufficiently far to the right. It therefore has a real root greater than one. This proves the full boundary $p=1/(1+H)=11/16$. Noncommutation alone gives no such conclusion, as the centred triangular shear below illustrates.

## Expected bursts at a repeated pole

**N1.** For real $A_t=a_t I+\gamma N$ of size $n$, $N$ the unit superdiagonal, let $m=\mathbb E a_t$ and $r=\mathbb E a_t^2>0$. Start at $e_n$. Each term sending the state up $j$ places chooses $j$ steps for the shift and takes $a_t$ at every other step. Squaring pairs two subsets with overlap $\ell$. There are $t-2j+\ell$ common scalar factors and $2(j-\ell)$ unpaired ones. Independence gives the entire time curve

$$E_t=\sum_{j=0}^{\min(n-1,t)}\gamma^{2j}\binom tj
\sum_{\ell=\max(0,2j-t)}^j\binom j\ell\binom{t-j}{j-\ell}
r^{t-2j+\ell}m^{2(j-\ell)}.$$

For complex scalar poles replace $r,m^{2(j-\ell)}$ by $\mathbb E|a_t|^2,|\mathbb E a_t|^{2(j-\ell)}$ and use $|\gamma|$. The curve is for this initial vector. For arbitrary inputs use the lifted trace, or maximise over unit inputs by taking $\lambda_{\max}((\mathcal L^*)^t I)$.

The combinatorial factor is a positive constant times $\binom{t}{d}$ with $d=2j-\ell$. Thus after onset each nonzero term has successive ratio $r(t+1)/(t+1-d)$. At $t=32$ even the bound with $d=2(n-1)$ is below one for the tabulated blocks and decreases thereafter. Exact Kronecker iteration through 32 therefore certifies the global peaks. A lower asymptotic radius by itself would give no comparison of peaks.

For a genuine leading cubic take the three-state block, $a=3/4$, $\gamma=2$, but replace the second superdiagonal link $(2,3)$ by $\gamma\epsilon_t$ for independent fair signs. This is $F=a I+\gamma N$, $K=-\gamma e_2e_3^T$, $p=1/2$, $s=2$. The packet matrices fail to commute and still share their triangular basis. A sign injected on step $j$ has $t-j$ opportunities to shift again. Mixed sign products average to zero. Hence

$$E_t=a^{2t}+t\gamma^2a^{2t-2}+\gamma^4a^{2t-4}\sum_{j=1}^t(t-j)^2.$$

The last sum is $t(t-1)(2t-1)/6=\binom t2+2\binom t3$. The same tail proof applies. This mechanism removes the quartic term present for coherent shifts.

**Physical coordinates.** The equation $\ddot b+2\alpha\dot b+\alpha^2b=u$ describes a critically damped relative swing or the charge of a series circuit with $R/L=2\alpha$, $1/(LC)=\alpha^2$ and applied voltage $Lu$. With $y=\dot b+\alpha b$, the pair satisfies $\dot b=-\alpha b+y$, $\dot y=-\alpha y+u$. An added first-order drive $\dot u=-\alpha u$ extends the chain to three. Forward Euler with step $h$ in coordinates $(b,hy/\gamma,h^2u/\gamma^2)$ gives precisely $F$ at $h\alpha=1/4$. A sampled proportional correction of all coordinates implements $K=-I$ in the first experiment. The centred experiment instead reverses the drive link on reception. These are idealised actuators. Changing the coordinate scales changes a Euclidean peak, so a factor of 91 in this example cannot be read as a measured heating factor.

## Physical experiments and controls

All three experiments fix the gain or storage policy before drawing the test paths. No packet histories enter parameter selection. Matching paths within an experiment reduces noise in pairwise comparisons. It also means that reusing a path on another network or attitude supplies no additional independent packet sample.

### A. Two-machine swing with zero-injection interiors

**N0 setup, N1 panel.** [Incidence](incidence.json) follows the IEEE 14, 30 and 57 bus cases in [the power flow archive](https://labs.ece.uw.edu/pstca/), using the same endpoint order as the [earlier incidence panel](https://github.com/aska-physical/works/pull/44). There are 20, 41 and 80 undirected circuits, retaining parallel edges. Only connectivity comes from the cases. The susceptances, inertias, damping and placement are synthetic.

Linearise the lossless inertial Kuramoto equations at equal phase, so $\sin(\theta_i-\theta_j)$ contributes $\theta_i-\theta_j$. Keep buses 1 and $n$ dynamic and treat all interiors as algebraic and injection free. [Kron reduction](https://arxiv.org/abs/1102.2950) eliminates vertex $v$ by adding $b_{iv}b_{vj}/\sum_k b_{vk}$ to every remaining pair of its neighbours. The code independently checks the resulting effective susceptance $g$ by harmonic extension with boundary values one and zero, including zero flow residuals at every interior. The reduced Laplacian is $g(1,-1)^T(1,-1)$.

Give both machines inertia $2/g$ and damping 4. Subtraction eliminates the common angle and yields the relative equation $\ddot\theta+2g\dot\theta+g^2\theta=0$. This tuning keeps every graph critical, so the comparison includes retuning inertia when rewiring. It does not isolate the effect of geometry at fixed inertia.

Take an Euler step of length $1/8$. A received wide-area measurement of $y=\dot\theta+g\theta$ applies a relative velocity increment $-sQ(y)$, split equally with opposite signs across the two machines. This feedback changes damping and stiffness together. For $e=g\theta$, $f=1-g/8$ the exact step is

$$e'=fe+(1-f)y,\qquad y'=fy-s\xi Q(y).$$

With ideal telemetry $Q(y)=y$ the lift radius is $\max(f^2,pf^2+q(f-s)^2)$. The first coordinate sets a floor. The choice $s^*=f>0$ minimises the second component and attains that floor, as does every $0<s\le2f$ for the full radius. The optimum is therefore a tie on the full space. It need not minimise a particular finite-horizon cost under quantisation.

Start at $(e,y)=(0,1)$. Mechanical energy relative to its initial value is $e^2+(y-e)^2$. The exact calculation propagates the moments of $(e^2,ey,y^2)$, clearing denominators with integers. For seed 7001 at $p=3/8$ it also enumerates four steps directly in angle and speed. The panel uses binary64 evolution and rounds only the combined signal. FP16 uses nearest binary16. For INT8 and INT4, round $Ly/2$ to nearest even, clip to $[-L,L]$ and decode by $2/L$ with $L=127,7$ respectively.

Seeds 7001 through 7020 give independent integer branch draws from one through seven. For each seed use a second stream offset by 20,000 to perform twice as many accepted edge swaps as circuits, requiring four distinct endpoints and connectivity, allowing parallel circuits. This preserves each labelled degree and keeps the same weights by edge index. It gives a matched control, without a claim of uniform sampling over graphs. Packet seeds 31001 through 31020 each provide eight independent 24-step masks, shared across the entire panel. Draw an integer in $[0,7]$ and drop below $8p$. The standard error is the sample standard deviation of the 20 batch means divided by $\sqrt{20}$ conditional on these graphs. It does not measure the influence of rare paths absent from the sample.

In `swing.json` the first effective susceptance in each group is exact. Each `unstable` entry counts linear radii at least one. The `ideal` entries average the exact linear costs after conversion to binary64. Each rate has three gains per format in README order. Among the 120 graphs one rewired 57-bus case already fails unbiased decay at $3/8$. At zero loss fixed and unbiased histories coincide exactly.

### B. Scattering from a shunted resonator

**N1.** Take a narrowband cavity with a parallel dissipative shunt, capacitance and small-signal Josephson inductance. At a fixed stable bias the linearised junction current has positive slope in flux. Absorb its inverse slope into $L$. In normalised units choose $G=1/8$, $C=5/4$, $L=1$, $\omega=1$. The detuning gives $Y=G+i(\omega C-1/(\omega L))=1/8+i/4$. At unit line admittance the total voltage and current obey $1-f=Y(1+f)$, the usual [one-port reflection law](https://ximera.osu.edu/em/electromagnetics/smithChart/digInSmithChartImpedanceAdmittanceExamples). Assume unit round-trip phase. Each round trip returns the reflected amplitude plus a sampled coherent correction,

$$f=(1-Y)/(1+Y)=(59-32i)/85,\qquad k=-(5/4+i/2)f.$$

This is a single-frequency scattering step for a superconducting readout circuit with a dissipative port. The junction remains linearised throughout. There is no prediction of nonlinear switching or amplifier noise. With $|f|^2=53/85$, $|f+k|^2=5|f|^2/16$ and $|k|^2=29|f|^2/16$ we get $p_{\max}=1095/2632$ and $s^*=20/29$. For $r<1$ the scalar Lyapunov solution for unit forcing is $1/(1-r)$. At equality the homogeneous energy persists and the forced sum diverges.

The code stores complex numbers as pairs of fractions and lifts the conjugate channels $(f,\bar f)$ together. The two off-diagonal covariance multipliers are $pf^2+q(f+sk)^2$ and its conjugate. Keeping them checks the conjugation convention even though the scalar energy itself is real.

Start at unit amplitude. With $j$ receptions through step $t$ the energy is $|f|^{2(t-j)}|f+sk|^{2j}$. The exact recursion moves surviving mass to $j$ or $j+1$ with probabilities $p,q$, discarding every path as soon as the energy exceeds four. Six-step direct complex multiplication checks this recursion. Packet seeds 42001 through 42020 each supply 512 paths per rate, drawing exactly from the rational reception law, with common masks across gains. The rows in `exact.json` give radius, survival rounded to eight decimal places, total survivors and the smallest and largest batch counts. In particular 8,597 paths survive at the boundary even though there is no strict mean-square decay.

### C. Rendezvous error after the last fix

**N0 dynamics, N1 storage experiment.** Use radial, along-track and cross-track coordinates $(x,y,z)$, then their velocities, with unit orbital rate. The [Clohessy–Wiltshire equations](https://ntrs.nasa.gov/api/citations/19740004369/downloads/19740004369.pdf#page=67) for small relative motion about a circular orbit read

$$\ddot x=3x+2\dot y,\qquad \ddot y=-2\dot x,\qquad \ddot z=-z.$$

For their first-order generator $A$, use implicit midpoint $T=(I-A/16)^{-1}(I+A/16)$. The rational step preserves $\|\dot r\|^2-3x^2+z^2$ exactly. The sign of this integral is indefinite. It supplies a check on the physics and cannot certify decay.

A full-state sensor fix replaces the estimate with independent zero-mean error of covariance $C_0$. A missed fix propagates $C\mapsto TCT^T$ without process noise. This reset policy differs from fusing the measurement with the prior. Position is always the leading marginal of the six-dimensional result. For $i=0,\ldots,19$, $v=(i+2,2i+5,7+(i\bmod 5))^T$, take

$$C_0=\operatorname{diag}\left(I_3-(1-2^{-26})vv^T/(v^Tv),\ 1/64,\ 1/128,\ 1/256\right).$$

These constructed thin ellipsoids stress the storage precision. Start with a fix at time zero. At step 12 the age $a$ since the last fix has mass $qp^a$ for $0\le a<12$ and $p^{12}$ at 12. Compute $C_a=T^a C_0(T^a)^T$ exactly. The code also verifies the unconditional recurrence $\bar C'=qC_0+pT\bar C T^T$ against the age law over four steps. Seeds 53001 through 53020 each supply 512 independent 12-step histories, matched over orientations, rates and formats.

Store the **conditional** covariance at readout. No rounded values feed back into the orbit. Direct storage converts through binary64 into FP16 or FP32. On a failed exact positivity test of these dyadics, add one spacing at the largest reference diagonal to every stored diagonal and round again. Double the shift from the same original storage until the test passes. This policy seeks a sufficient common shift and makes no minimality claim.

For the alternative, diagonalise the reference in binary64 with symmetric Jacobi rotations, check the reconstruction residual, and round the entries of $U\sqrt{\Lambda}$. Retain the factor and assess its exact dyadic Gram matrix. This costs $n^2$ stored numbers versus $n(n+1)/2$ independent entries for a symmetric matrix. In both strategies strict positivity is tested by exact leading pivots. The distortion of stored $S\succ0$ relative to $C\succ0$ is

$$D(C,S)=\frac{\operatorname{tr}(C^{-1}S+S^{-1}C)}{n}-2
=\frac1n\sum_j(\lambda_j+\lambda_j^{-1}-2),$$

where the $\lambda_j$ are eigenvalues of $C^{-1/2}SC^{-1/2}$. Each term is nonnegative and vanishes only at one. Inverses and per-cell traces are rational. The age-weighted and Monte Carlo averages are floating summaries. Positivity after either policy holds in all $20\cdot13\cdot2\cdot2=1040$ cells. Positive factors can still give substantial distortion in half precision.

## Why does the distinction persist?

BEDROCK_MARKER: YES

**Why can a correct average trajectory hide growing energy?** The drive is sampled before squaring. Average the two outcomes after squaring instead and the missing term is exactly

$$\mathbb E[A^\dagger A]-\mathbb E[A]^\dagger\mathbb E[A]
=\mathbb E[(A-D)^\dagger(A-D)]=pqs^2K^\dagger K\succeq0.$$

Unbiased compensation makes this Jensen gap $(p/q)K^\dagger K$. The gain recovers the first moment by enlarging each surviving impulse, which enlarges its squared cost faster.

**Why can a stable second moment still exceed a finite energy budget?** A displacement can spend several steps feeding another coordinate. For $J=a I+\gamma N$, the resolvent is $\sum_{j=0}^{n-1}\gamma^jN^j/(z-a)^{j+1}$. Its corner alone has magnitude $|\gamma|^{n-1}/|z-a|^n$. Thus the $\varepsilon$-[pseudospectrum](https://people.maths.ox.ac.uk/trefethen/publication/PDF/1997_72.pdf) reaches out at least to the open radius $(\varepsilon|\gamma|^{n-1})^{1/n}$. A perturbation in the return corner can move poles at that scale. A strictly upper triangular variation cannot. The finite-time calculation counts the very same forward transfers before any return path is added.

**Why can't a larger correction replace the observation?** For uniform sampling at rate $f_s$, tones separated by $f_s$ coincide at every sample. The [Nyquist–Shannon reconstruction condition](https://www.cs.cmu.edu/~15322/book/ch07/01.html) for an ideal baseband signal of bandwidth $B$ uses $f_s>2B$. Bernoulli thinning leaves an irregular schedule. For any prescribed run length $m$ and $0<p<1$, independent disjoint windows each have probability $p^m$ of complete loss, so arbitrarily long gaps occur almost surely. Comparing $qf_s$ with $2B$ alone gives neither a reconstruction guarantee nor the packet stability ceiling. A known finite-dimensional plant can be predicted through gaps. A new disturbance inside a gap can first be inferred only through later information.

**What could distinguish the mechanisms experimentally?** Hold the mean reception rate fixed and vary the distribution of gap lengths. With a two-state loss process one can propagate a separate second moment per channel state and couple them by the transition probabilities. Compare peak mechanical energy and the distribution of first exits with the independent case at the same rate. Repeat with inertia held fixed, then with the telemetry clip disabled. Those controls would separate losses due to time correlation, critical tuning and saturation. The present calculations certify only the specified independent draws and physical reductions.
