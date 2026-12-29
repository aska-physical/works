# Does an ellipsoid have a precision threshold?

A rational symmetric block with diagonal $a+d$ and off-diagonal $a-d$ has eigenvalues $2a,2d$. If $a$ is representable and $0<d<a$, the stored block loses strict positivity exactly when both entries round to $a$. Its boundary is half the smaller neighbouring gap, with the midpoint rule deciding equality. For binary precision $p$, above the normal floor this gives $\kappa_*\in(2^p,2^{p+1}]$, including the upper endpoint at a power of two. The block stays positive semidefinite. This calculation exploits a repeated entry and a specific orientation.

## Vary only the smallest variance

Use normalised units, $0<x\le1/32$ and $C(x)=Q\operatorname{diag}(1,1/32,x)Q^T$. The columns are the along-track, cross-track and radial axes. The deterministic sample consists of 20 signed integer quaternions drawn from the cube $[-1000,1000]^4$ with separate integer seeds 91001 through 91020. The quaternion formula divides quadratic numerators by the squared norm. Each rotation is rational, orthogonal and proper since quaternion conjugation preserves length and orientation. The distribution is discrete and is not Haar. No fit or seed selection enters.

For six dimensions append variances $1/2,1/8,1/16$ and use the orthogonal frame

$$W=\frac15\begin{pmatrix}4Q&-3Q\\3Q&4Q\end{pmatrix}.$$

This mixes position and velocity after nondimensionalisation and gives nonzero cross-covariances. The small axis in six dimensions is a joint state direction. This is a synthetic covariance family, with no fitted trajectory or claim about the prevalence of failures in service. In both families $\kappa=1/x$. The probes $10^{-6},10^{-12}$ test axis ratios $10^3,10^6$. Two more probes, $u/2,u/32$ with $u=2^{-p}$, deliberately stress each format, including binary64 well beyond that physical range.

## Exact first loss, even if the sign later recovers

Let $A=C(0)$, $v$ be the third frame column, $R$ entrywise rounding to nearest with even ties, and $\eta$ the smallest positive subnormal. Each entry is $A_{ij}+xv_iv_j$. The following is an exact finite test for this family.

1. The componentwise storage bound is $|R(z)-z|\le u|z|+\eta/2$ in the finite range. Hence $\|R(C)-C\|_2\le u\|C\|_F+n\eta/2<2u$ for both spectra and all three formats. Therefore $x\ge2u$ is safe. In particular the full nominal binary64 range here is safe for **one rounding**.
2. In $0<x<2u$ each nonconstant entry changes only at $x=(m-A_{ij})/(v_iv_j)$ for a midpoint $m$ of consecutive format values. Sort these rational events, grouping simultaneous crossings. At a crossing test the actual even tie independently of both open cells. In every open cell the matrix is constant. Check positive definiteness by signs of leading integer minors. The first nonpositive result in descending $x$ gives an exact infimum in $\kappa$, and a separate bit says whether it is attained. If no cell or tie fails, there is no finite onset.
3. The implementation walks to the next neighbour from the current value. An independent test constructs all events from signed integer ranks, traverses them upwards and tests the sign by recursive congruences. The two procedures agree on all 120 first boundaries.

For example, binary16 seed 91002 in three dimensions first loses positivity just beyond $\kappa=7734910856183808/518101150795$. Seed 91017 reaches the boundary at $455426341666816/111270937227$, including the tie. Seed 91001 never loses it. An aligned binary16 frame simply underflows at $x=2^{-25}$, inclusive. There is no orientation-independent window.

Separately the numerical panel forms $(R(Q)R(\Lambda))R(Q)^T$ by column scaling and matrix multiplication and mirrors the lower triangle. This second operator includes frame, variance and arithmetic errors. Its measured signs are separate from the exact one-round theorem.

## What is the minimum shift?

For an unrounded indefinite stored matrix $B$, adding a real shift to its exact entries needs $\delta>-\lambda_{\min}(B)$ for strict positivity. The infimum generally fails. For the experiment we instead retain the source $C$ and store $B(\delta)=R(C+\delta I)$. This choice matters when the original diagonal has already been discarded.

Only diagonal entries move, at exact events $\delta=m-C_{ii}\ge0$. Traverse their merged sequence from zero and inspect each endpoint and open interval. The first cell or tie with all positive pivots gives the exact storage infimum and inclusion flag. The predicate is monotone by diagonal ordering. For the joint test also require library Cholesky success, and in binary16 success of the native half loop. Search in order even if this joint predicate is nonmonotone. The first admissible representable shift is the first passing tie representable in the format or the least format number strictly above a passing open cell's lower endpoint that lies inside the cell. The code tests both and replays the chosen shift from the original rational covariance.

This proves minimality for the specified predicates and arithmetic path because the stored matrix is constant between events. The library part is empirical and machine dependent. Termination for this bounded family also follows from taking a sufficiently large representable diagonal, for example 256, making the diagonal dominant with tiny relative off-diagonals. The finite scans here terminate much earlier. A second exact oracle checks the storage infimum itself, both adjacent cells where defined, and the chosen machine shift. It uses a rational displacement smaller than the reciprocal product of the endpoint denominator and a common multiple of the event denominators.

## A cost that a success bit misses

For a true SPD covariance $C$ and an SPD stored model $B$, define $E(C,B)=\sqrt{\operatorname{tr}((C^{-1}B-I)^2)}$. Similarity to a symmetric positive definite matrix before subtracting the identity makes this a Euclidean norm of eigenvalue displacements. Therefore for any $r\ne0$,

$$\frac1{1+E(C,B)}\le
\frac{r^TB^{-1}r}{r^TC^{-1}r}\le 1+E(B,C).$$

Indeed the squared-distance ratio lies between the extreme eigenvalues of $B^{-1}C$, which are the reciprocals of those of $C^{-1}B$. The code rounds both square roots outwards with integer square root at scale $10^{20}$. It records the exact ratio $xv^TB^{-1}v$ for the weak direction and both rational bounds for all directions. With no rounding and $B=C+\delta I$, the ratio is a weighted average of $\lambda_i/(\lambda_i+\delta)$, so the worst relative decrease is exactly $\delta/(x+\delta)$. Entry rounding can reverse the bias.

For the alternative retain $U=R(Q)$ and $s_i=R(\sqrt{\lambda_i})$ individually, using the six-dimensional frame when appropriate. If $U$ is invertible and every $s_i>0$, the represented model $U\operatorname{diag}(s_i^2)U^T$ is SPD by congruence. The same bound applies. Evaluate $\|\operatorname{diag}(1/s_i)U^{-1}r\|^2$ by a frame solve. Substituting $U^T$ silently assumes orthogonality after rounding. The native trial stores the probe in the same format and promotes half solves and accumulation to single. Its finiteness is checked separately from the exact model bias. The factor path avoids covariance Cholesky entirely. Quantisation of the frame can still matter greatly in a thin ellipsoid.

The negative squared distances here are exact evaluations on invalid stored covariances. A collision probability also depends on the encounter projection, distribution, relative motion and hard-body region. No probability or operational classification is inferred. For the distinct covariance remediation problem see [M. D. Hejduk, Three CA-Related Covariance Issues and Their Solutions](https://ntrs.nasa.gov/citations/20190026790).
