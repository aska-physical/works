# What changed when the pivot disappeared?

## A face whose small direction can be followed exactly

**N0.** Order inertia as positive, negative, zero. Take $D>0$ diagonal and $A$ with $n$ rows and $m$ columns. Completing the square in the augmented quadratic form gives

$$
-x^TD^{-1}x+2y^TAx
=-(x-DA^Ty)^TD^{-1}(x-DA^Ty)+y^TADA^Ty.
$$

The change of variables is rational, triangular and invertible. Thus Haynsworth additivity gives $\mathrm{In}(K)=(0,m,0)+\mathrm{In}(S)$, so $\mathrm{In}(K)=(n,m,0)$ iff $S\succ0$. This is equivalent to full row rank since $y^TSy$ is a positive weighted sum of squares unless $A^Ty=0$.

**N1.** Let $0<\mu\le1/2$ be rational, $a=(1,-1)^T$, $b=(1,1)^T$, and take the columns $a,-a,b,b$. For three rows append zero to each column and include $e_3,e_3$. Minimise $x_1+x_2$ subject to $Ax=2\mathbf1$, $x\ge0$. The central point has $x=(\mu,\mu,1,\ldots,1)$ and equality multiplier $y=(-\mu/2,-\mu/2)$ with an additional $-\mu$ for row three. Its slack $s=c-A^Ty$ is $(1,1,\mu,\ldots,\mu)$, so $x_js_j=\mu$. The first two bounds become active and $D_{jj}=x_j/s_j$ gives exactly the two proposed scales.

In the two orthogonal directions $S=2\mu aa^T+2bb^T/\mu$ has eigenvalues $4\mu,4/\mu$. The third eigenvalue, when present, is $2/\mu$. Hence $\det S=16(2/\mu)^{n-2}$ and $\kappa_2(S)=\mu^{-2}$.

Use the congruence $K_s=UKU$ where $U$ multiplies just the first two primal variables by $\mu$. The primal block becomes $-\mu I$ and the coupling columns become $\mu a,-\mu a,b,b$ with the optional third pair unchanged. Each pair contributes one null direction of the coupling and therefore one eigenvalue $-\mu$ of $K_s$. On the remaining directions the two by two blocks have diagonal $(-\mu,0)$ and off-diagonal $\sigma$ with $\sigma^2=4\mu^2,4$ and optionally $2$. This gives

$$
\det(zI-K_s)=(z+\mu)^n
(z(z+\mu)-4\mu^2)(z(z+\mu)-4)(z(z+\mu)-2)^{n-2}.
$$

The two roots per pair are $(-\mu\pm\sqrt{\mu^2+4\sigma^2})/2$. The smallest absolute eigenvalue is $\mu$, since even the smaller active root in magnitude is $(\sqrt{17}-1)\mu/2>\mu$. Thus

$$
\kappa_2(K_s)=\frac{\sqrt{16+\mu^2}+\mu}{2\mu}.
$$

These are rational operators and polynomial identities. Their roots need not be rational. The verifier compares characteristic polynomials by interpolation in $z$ at four sample barrier values for each size. The block decomposition proves the statement for the interval. Conditioning depends on the chosen coordinates. Full rank alone does not force either exponent.

### Which operation loses the direction?

In two rows, allow $a=(t,-1)^T$, $b=(1,t)^T$ with the same columns and right hand side $2b$. The multiplier becomes $-\mu b/(1+t^2)$. The normal eigenvalues are $2(1+t^2)$ times $\mu,1/\mu$, and

$$
S=\frac{2}{\mu}\begin{pmatrix}
1+t^2\mu^2 & t(1-\mu^2)\\
t(1-\mu^2)&t^2+\mu^2
\end{pmatrix}.
$$

Write $u=2^{-p}$ with $p=24,53$ and use nearest with even ties. At $t=1$ and dyadic $\mu=2^{-e}$ the prefactor is an exact power of two. The nearest neighbours below and above 1 are $1-u$ and $1+2u$. Both entries round to 1 after removing that prefactor iff $\mu^2\le u/2$. Otherwise the diagonal exceeds the off-diagonal after rounding. This proves the first **storage** loss at $e=13,27$ within normal range. It gives no universal first solver failure for arbitrary matrices or assembly schedules.

At the same exponents use $t=11/16,13/16$ respectively. The oracle checks the preceding dyadic point is stored SPD and the threshold matrix is precisely $2bb^T/\mu$. Its first pivot has a power-of-two square root and the trailing update subtracts two equal representable numbers. The second Cholesky pivot is exactly zero.

For the eigensolver write the stored entries as $A,B,C$ in triangular order. In these examples $A>C>0$ and $2B>A-C$. The [two by two symmetric kernel](https://raw.githubusercontent.com/Reference-LAPACK/lapack/master/SRC/dlaev2.f) computes the large root $L$ from the trace and the scaled radius $2B\sqrt{1+((A-C)/(2B))^2}$. The small root uses $(A/L)C-(B/L)B$. Rounding each operation separately gives $-1/2048$ and $-1/67108864$. `tiny_root` uses integer square root and a squared midpoint comparison for the only radical. These are exact results for that evaluation order. The measured EVD minima agree. Fusion or a different kernel could change them.

### A successful factorisation can still move the step

**N0.** Add $-\delta_p I$ and $+\delta_d I$ to the diagonal blocks of $K$, with both parameters nonnegative. Write $D_p=(D^{-1}+\delta_p I)^{-1}$. For right hand side $(f,g)$ the shifted solve satisfies

$$
B y'=g+AD_pf,\quad B=AD_pA^T+\delta_d I,\qquad
x'=D_p(A^Ty'-f).
$$

The Schur eigenvalues are bounded below by $\delta_d$ and full row rank already suffices when $\delta_d=0$. Exact inertia is unchanged. With $C=ADA^T$ and $Cy=g+ADf$, subtraction gives

$$
y'-y=B^{-1}[(C-B)y+A(D_p-D)f],\qquad
x'-x=D_pA^T(y'-y)+(D_p-D)(A^Ty-f).
$$

Define $E(C,B)^2=\mathrm{tr}((C^{-1}B-I)^2)$. By similarity to the symmetric relative perturbation this is the sum of squared deviations of the generalised eigenvalues from one. In the norm $\|v\|_C^2=v^TCv$, $B^{-1}C-I$ has operator norm bounded by $E(B,C)$, since it is self-adjoint there. Consequently

$$
\|y'-y\|_C\le E(B,C)\|y\|_C+
\|B^{-1}A(D_p-D)f\|_C.
$$

For a common right hand side the second term vanishes. The relative inverse eigenvalues then lie between $1/(1+E(C,B))$ and $1+E(B,C)$. If a column is $a_j$, the change of its slack is at most $\sqrt{a_j^TC^{-1}a_j}\|y'-y\|_C$ by Cauchy–Schwarz. The primal equality residual is exactly $Ax'-g=-\delta_d y'$. A claim about dual feasibility needs a separate slack test.

**N1.** For that test use $D=I$, columns $(1,0),(0,2),(1,1),(1,-1)$, $c=(2,3,1/16,3)$, $g=0$, $f=A^T(-1,1)^T$. Start the multiplier at zero and take a full step. The unshifted step is $x=0$, $y=(-1,1)^T$. Multiplying the shifted Schur equation by $1+\delta_p$ makes its right hand side common. The comparison is now between $C=\mathrm{diag}(3,6)$ and $B_* = C+\tau I$ with $\tau=(1+\delta_p)\delta_d$. Hence

$$
y'=\left(-\frac3{3+\tau},\frac6{6+\tau}\right)^T,\qquad
s'_3=\frac1{16}-\frac{3\tau}{(3+\tau)(6+\tau)}.
$$

The third slack is negative precisely when $\tau^2-39\tau+18<0$. At $(1/2,2)$ the step is $(-1/2,2/3)^T$, giving $s'_3=-5/48$ and $\|y'-y\|_2^2=13/36$. The two squared discrepancies $E(C,B_*)^2,E(B_*,C)^2$ are $5/4,13/36$. This is an explicit linear step with a dual-feasibility test. A line search can shorten it.

## What the numerical run measures

**N1.** [audit.py](audit.py) rounds the rational inputs once, before calling the routines. It does not use a floating Gram product to define the reference. The panel has 24 independent parameter choices per construction, each at five levels $l=-2,\ldots,2$. For index $i=0,\ldots,23$ put $t=(37+2i)/64$, $m=2^{-\lceil p/2\rceil+l}$.

* Use the tilted normal matrix at $\mu=m$.
* For the Läuchli construction stack the row $v^T=(1,t,1+t)$ above $mI$, then form $vv^T+m^2 I$.
* Form the Vandermonde Gram matrix with rows $(1,z,z^2)$ at $z=1-h,1,1+h$, $h=t2^{-\lfloor p/4\rfloor+l}$. The three nodes are distinct.
* Use the symmetric border with first row $(a,b)=((1031+17i)/1024,(733+23i)/1024)$ and last diagonal $b^2/a+u2^l$. Its Schur complement is strictly positive.

The rational verifier applies Sylvester's criterion before and after rounding. Here are four witnesses with positive stored leading minors. The full dyadic entries and exact determinants are in `spd` under `witnesses` in [summary.json](summary.json).

| Precision | Construction | Index | Level | Lower POTRF | Minimum from EVD |
|---|---|---:|---:|---|---:|
| FP32 | Vandermonde | 0 | −2 | passes | −5.4562143e−8 |
| FP32 | Vandermonde | 0 | −1 | fails | +2.2010443e−7 |
| FP64 | Läuchli | 3 | 2 | passes | −4.4409537e−16 |
| FP64 | Vandermonde | 0 | 1 | fails | +3.7969150e−16 |

Direct calls use SPOTRF / DPOTRF and SSYEVD / DSYEVD, with the lower triangle and eigenvectors enabled for EVD. The signs from [eigh](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.eigh.html) with `driver="evd"` are checked against the direct driver. We also run [cholesky](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.cholesky.html) on the same row-major arrays. The upper and lower update orders can give different final pivots. We record those decisions separately. For [ldl](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.ldl.html) the signs of returned one and two dimensional blocks are evaluated as dyadics, including singular blocks. That gives the inertia of the factorisation.

The standalone SPD shift is $32u\,\mathrm{tr}(M)I$. Here the storage error in spectral norm is at most $u$ times the shifted Frobenius norm, hence at most $u(1+32nu)\mathrm{tr}(M)$, below the shift. This ensures stored positivity in the range tested. Recovery of every failed POTRF is a finite observation.

For the barrier sweep repeat each tilt at $e=13,21,29$ or $27,35,43$ with $\mu=2^{-e}$. Shift by $\delta_p=\delta_d=\mu/64$ before primal scaling. For the solve additionally transform the first two multiplier coordinates by the matrix with columns $a,b$, an exact congruence aligning the orthogonal directions. LDLᵀ gives the expected inertia with and without alignment. EVD on the shifted aligned system gave it 120/144 and 144/144 times.

Every forward test uses the known solution $(1,-2,3,-4,\ldots)$ in the coordinates being solved. Form its right hand side exactly with the original unshifted operator and round to FP64. Use the Cholesky factor for the SPD tests and the permuted triangular and block factors for the augmented tests. Six corrections use FP64 residuals against the FP64 unshifted matrix and solve in factor precision. Success means relative infinity error at most $10^{-5}$. This includes the effects of rounding the right hand side and computing the residual. Refinement cannot change the inertia returned by a factorisation.

## A rational fold on the IEEE 118-bus incidence

**N1.** [branches.json](branches.json) retains the first two endpoint fields and $10^5 X$ from all 186 branch rows of the [archived common data file](https://www2.ee.washington.edu/research/pstca/pf118/ieee118cdf.txt), in order, including parallel lines. The file's branch count heading is inconsistent with its rows. We use the rows through the branch terminator. For this experiment set all taps to one and omit resistance, charging and shunts. Each series admittance is $-i/X$ per unit. Bus 69 is fixed at $1+0i$. Buses 77 and 80 take constant complex power. All other buses have zero injection. These choices replace the dispatch, loads and controls of the original test case.

With nonzero voltages each zero injection imposes zero current. Eliminating one such node of the susceptance Laplacian adds $b_{ij}b_{ik}/\sum_l b_{il}$ between each pair of neighbours $j,k$. Each pivot is positive. Minimum degree with bus number breaking ties keeps the 115 eliminations sparse. The retained triangle has slack links $a,b$ and mutual link $h$, about $15.20609,11.26300,44.84461$ on the archived graph. All subsequent calculations start from their rational values. The harmonic extension of terminal voltages with positive real parts has positive real parts throughout.

For each index $i=0,\ldots,23$ use $t=(65+i)/100$, $p=t/2$, $q=(1-t^2)/4$. The two demands are $\lambda g_j(p+iq)$ with $g_1=a,g_2=b$ and $i$ in the complex expression denoting the imaginary unit. Each null uses the same normalised loading direction with its own reduced links. Digest bytes from the index and attempt number select pairs of branches. Exchange second endpoints only for four distinct endpoints, stopping at the first connected graph after at least 186 accepted switches. Degrees and the reactance multiset are preserved. Parallel lines are allowed. This matches the normalised fold location, while total physical demand can change.

### Is the fold real or a consequence of imposing equal voltages?

At equal terminal voltages $z=x+iy$, injections divided by the local slack link are $P=y$ and $Q=x^2+y^2-x$. Balance requires

$$
y=-\lambda p,\qquad (2x-1)^2=\Delta=1-4q\lambda-4p^2\lambda^2
=(1-\lambda)(1+t^2\lambda).
$$

There are two nearby real branches for $\lambda<1$ and they meet at $x=1/2$. Could unequal voltages continue beyond the fold? Sum the active injections. The mutual flow cancels, fixing the weighted mean of $y_j$ at $-\lambda p$. The reactive balance gives

$$
\sum_j g_j[(x_j-1/2)^2+y_j^2]+h|z_1-z_2|^2
=(a+b)(1/4-\lambda q).
$$

The left side is at least $(a+b)\lambda^2p^2$. Thus $\Delta\ge0$ is necessary for **any** such solution, and equality forces both voltages to coincide at the stated fold. The equal-voltage construction supplies sufficiency near the fold.

Differentiate injections in angle and log magnitude at equal voltages. With $r=x^2+y^2$ the symmetric reduced Jacobian, in bus order, is

$$
J=\begin{pmatrix}x&y\\y&2r-x\end{pmatrix},\qquad
H=\mathrm{diag}(a,b)\otimes J+
hr\begin{pmatrix}1&-1\\-1&1\end{pmatrix}\otimes I_2 .
$$

Indeed $dz=iz\,d\theta+z\,d\log|z|$ and the mutual line at equal voltages contributes $hr$ times each coordinate difference. This Jacobian is the Schur complement after eliminating the interior. At zero interior current its linearised power equations are equivalent to the linearised current equations by invertible voltage multipliers. The grounded interior Laplacian is positive definite, so that elimination preserves the singularity test.

Whiten the bus weights by congruence. The remaining rank-one bus matrix has eigenvalues zero and $1/a+1/b$. Thus $H$ has the combined inertia of $J$ and $J+hr(1/a+1/b)I$, and its determinant is $(ab)^2$ times the product of their determinants. The verifier checks this product directly, transverse positivity at every probe and $\det J=r(2x-1)$. At the fold the repeated vector $(-y,x)$ spans the kernel. The reduced inertia goes from $(4,0,0)$ through $(3,0,1)$ to $(3,1,0)$. The scalar balance has second derivative 2 in $x$ and load derivative $q+2\lambda p^2>0$ at the fold. The transverse block is invertible. These give a simple saddle-node.

### Two ways to approach the singularity

For storage precision $d=11,24,53$, put $u=2^{-d}$ and $\epsilon=\pm cu$ for $c=1/16,1/4,1,4,16$. Both panels use $y=-\lambda p$ and $x=(1+s)/2$.

1. **Load test.** Set $\lambda=1+\epsilon$, $s=\Delta$. The sign of the determinant now tests existence on either side. This rational trial state satisfies active balance. Its normalised reactive mismatch is $(\Delta^2-\Delta)/4$. Away from the fold it generally lies off the solution curve. False stable means accepting above unit loading. False collapse means rejecting below it.
2. **Branch test.** Intersect $s^2=\Delta$ with $s=1-k\lambda$, $k=1+\epsilon$. The nonzero intersection is $\lambda=(2k-4q)/(k^2+4p^2)$. These are exact operating points. Here $1-\lambda=(k-1)^2/(k^2+4p^2)$, so both sides have subcritical demand. Positive $\epsilon$ selects the lower-voltage branch. Errors are low-branch acceptance and high-branch rejection. On the archived incidence raw POTRF makes 30/26, 20/37 and 28/42 such errors, raw EVD 30/26, 45/37 and 37/37. Each denominator is 120.

Store $H$ directly or first add $u\max_j H_{jj}$ to each diagonal. For the scaled comparison use the augmented matrix

$$
T=\begin{pmatrix}
-I_2/(hr)&I_2/a&-I_2/b\\
I_2/a&J/a&0\\
-I_2/b&0&J/b
\end{pmatrix}.
$$

Eliminating its first block gives $RHR$ for $R=\mathrm{diag}(1/a,1/a,1/b,1/b)$. Positive $H$ corresponds to inertia $(4,2,0)$ of $T$. Test it directly by EVD and LDLᵀ. For Cholesky form the positive-side Schur candidate from **stored** $T$ in working precision. Applying Cholesky directly to the indefinite augmented system would have no diagnostic value.

In `summary.json` the `grid` keys distinguish `ieee` and `null`, `load` and `branch`. Each pair contains two five-bin histograms in increasing $c$, with 24 trials per bin. The first gives erroneous accepts and the second erroneous rejects. The bin distances are exact fractions of unit loading on the load panel. On the branch panel they measure $|k-1|$. Each method sees the same underlying states. The largest sampled erroneous load distances in units of $u$ follow. A dash means no observed error on that side.

| Method | FP16 | FP32 | FP64 | Null FP16 | Null FP32 | Null FP64 |
|---|---:|---:|---:|---:|---:|---:|
| Raw POTRF | 1/1 | 1/1 | 1/1 | .25/.25 | 1/1 | 1/1 |
| Raw EVD | 1/1 | 4/4 | 4/4 | .25/.25 | 4/4 | 4/1 |
| Shifted POTRF | 4/– | 4/.25 | 4/.25 | 1/– | 1/.25 | 1/.25 |
| Shifted EVD | 4/– | 4/4 | 4/4 | 1/– | 1/4 | 4/1 |
| Scaled Schur POTRF | .25/.25 | 1/4 | .25/4 | .25/.25 | .25/1 | 1/1 |
| Scaled Schur EVD | .25/.25 | 4/4 | 4/4 | .25/.25 | 4/1 | 4/4 |
| Scaled KKT EVD | .25/.25 | 1/1 | 1/1 | .25/.25 | 4/4 | 4/4 |
| Scaled KKT LDLᵀ | .25/.25 | 1/1 | .25/1 | .25/.25 | .25/1 | 1/1 |

## Why does a small backward error change the decision?

BEDROCK_MARKER: YES

**Why does elimination cost a power of the barrier?** The normal operator is $FF^T$ for $F=AD^{1/2}$. Its extreme eigenvalues are the squared singular values of $F$. Here the active and inactive singular directions have sizes proportional to $\sqrt\mu$ and $1/\sqrt\mu$. Forming the Gram matrix squares their ratio. The diagonal spread of $D$ itself is already $\mu^{-2}$. Squaring that spread again would give the wrong exponent.

**Why can a sign change when the computation is backward stable?** For a symmetric positive matrix the distance in spectral norm to singularity is its smallest eigenvalue. Weyl's bound gives one inequality and subtracting that eigenvalue along its own unit eigenvector attains equality. A backward error of order $u\|M\|$ can reach that distance when $u\kappa_2(M)$ is of order one. Householder reduction followed by a tridiagonal eigensolve and the successive Cholesky updates round different operations. Their nearby matrices can lie on opposite sides of singularity. A small factor residual by itself cannot resolve which side contains the original input.

**Why does the physical branch end there?** Once active balance fixes the imaginary voltage, reactive balance leaves a square. At its minimum the derivative along the common voltage direction vanishes while the load derivative remains nonzero. Two voltages separated by $\sqrt{\Delta}$ coalesce. The weighted sum of the reactive equations excludes continuation at unequal voltages. A diagonal shift can supply a positive numerical pivot beyond that point. It cannot supply the missing real voltage.
