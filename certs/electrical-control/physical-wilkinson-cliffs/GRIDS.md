# At which voltage did the sign change?

Take a lossless network with positive rational series susceptances, all angles zero, slack voltage one and a single constant reactive demand $q$ at the last bus. All other free buses have zero injection. Write $G$ for the grounded susceptance Laplacian and $e$ for the last coordinate. The reactive mismatch is

$$F(V)=\operatorname{diag}(V)G(V-\mathbf1)+qe.$$

Positive voltages let us divide the interior equations by their bus voltages. The resulting harmonic extension of terminal voltage $v$ is unique. It lies between $v$ and one by the maximum principle. With $g=1/(e^T G^{-1}e)>0$, the last equation becomes

$$q=g v(1-v),\qquad q_*-q=g(v-1/2)^2,\qquad q_*=g/4.$$

This really is a simple fold. The load derivative is one in the scalar mismatch and the second voltage derivative is $2g$. At equilibrium, left scaling the reactive Jacobian by $\operatorname{diag}(V)^{-1}$ gives

$$M=G-g(1-v)ee^T/v.$$

The unscaled matrix has the same singularity and is similar to a symmetric congruence of $M$. This argument requires positive voltage and zero angle differences. It supplies no inertia test for a general nonsymmetric AC Jacobian.

## Two exact thresholds

Eliminate all free vertices except the last two. Write $h=M_{nn}$ and

$$M=\begin{pmatrix}A&B\\ B^T&D\end{pmatrix},\quad
S=D-B^TA^{-1}B=\begin{pmatrix}a&-b\\-b&h-c\end{pmatrix},\quad
t=c+b^2/a=G_{nn}-g.$$

Completing the square gives $z^TMz=\|x+A^{-1}By\|_A^2+y^TSy$ for $z=(x,y)$. The interior is grounded, hence positive definite. Congruence gives $\mathrm{In}(M)=\mathrm{In}(A)+\mathrm{In}(S)$. The last pivot is $h-t$, $\det S=a(h-t)$ and $v=g/(2g-(h-t))$. The high branch has $h>t$, the low branch has one negative direction, and equality gives one zero. Under independent uncertainty $|\delta h|\le r$ a strict branch is certified exactly when $|h-t|>r$. This is the sharp scalar distance to singularity in the chosen coordinate.

When $M\succ0$, minimising over $x$ proves $\lambda_{\min}(S)\ge\lambda_{\min}(M)$, and testing $x=0$ gives $\lambda_{\max}(S)\le\lambda_{\max}(M)$. Consequently $\kappa_2(S)\le\kappa_2(M)$. The large subtraction has a different sensitivity. For $U=A^{-1}B$, perturbations $E,F,H$ of $A,B,D$ and $A+E\succ0$, completing the square about the old minimiser gives exactly

$$\Delta S=H-F^TU-U^TF+U^TEU-(F-EU)^T(A+E)^{-1}(F-EU).$$

Thus for $\|E\|_2<\lambda_{\min}(A)$ an absolute norm bound is $\|H\|+2\|U\|\|F\|+\|U\|^2\|E\|+(\|F\|+\|E\|\|U\|)^2/(\lambda_{\min}(A)-\|E\|)$. The relative error along a soft mode can diverge. This identity covers perturbations of the inputs. A rounded solve and product can add further errors.

Let $R$ be one round to nearest with ties to even. Write $L(x)$ for the greatest format value no larger than $x$, and $C(x)=(L(x)+\mathrm{next}(L(x)))/2$. The predicate $R(h)>x$ switches at $C(x)$, including equality exactly when the upper endpoint has even significand. All entries of $M$ except $h$ in these graphs are exactly representable. Thus the respective input thresholds of $R(M)$ and $R(S)$ are

$$T_M=C(t),\qquad T_S=c+C(R(b)^2/R(a)).$$

For either path $j$, the open interval between $t$ and $T_j$ contains exactly its strict disagreements away from ties. Positive drift gives false alarms, negative drift hides a low branch. Evaluate the two endpoints separately. The least symmetric radius outside which all three signs agree is

$$r_*=\max(|T_M-t|,|T_S-t|).$$

Any smaller radius leaves an open interval of wrong signs when $r_*>0$. At the boundary use the actual tie. For one side only take the corresponding positive part. On the physical domain map the endpoints back by $v(h)$ and $q_*-q$ above. No scalar margin independent of the network, units or error model follows. For a separate full symmetric entrywise box $|E_{ij}|\le r$ about an SPD grounded $M$, the sharp robust radius is $1/(\mathbf1^T M^{-1}\mathbf1)$. Indeed $x^T(M+E)x\ge |x|^T(M-r\mathbf1\mathbf1^T)|x|$ because the off-diagonal entries are nonpositive. The rank-one downdate reaches singularity at that radius, attained by the all-negative error.

## Reversing the answer with one parameter

Use the grounded three-bus family

$$M_i=\begin{pmatrix}5&-i&-i\\-i&2i+1&-1\\-i&-1&h\end{pmatrix},\quad i=1,2.$$

The unloaded last diagonal is $i+1$. Both networks have nonnegative slack connections. Here $a=2i+1-i^2/5$, $b=1+i^2/5$, $c=i^2/5$. The entries below are $(T_M-t,T_S-t)/u$ with $u=2^{-p}$.

| $i$ | $t$ | binary16 | binary32 | binary64 |
|---|---|---|---|---|
| 1 | 5/7 | −5/14, 17/70 | −3/14, 69/70 | −5/14, 3/70 |
| 2 | 11/7 | 5/7, −27/70 | 3/7, −19/70 | 5/7, −13/70 |

For either $h=t\pm u/32$ the first network stores a positive full matrix and a nonpositive reduction. The second reverses both signs. These are exact statements about the stored entries. Even a nonsingular stored matrix can give the wrong solver verdict. For example, on the recorded binary32 run the first reduction at the positive offset passed Cholesky although the stored matrix was indefinite.

## A separate solver threshold

With the last diagonal the only varying input, unpivoted lower Cholesky has a fixed leading factor and last row up to the last diagonal. On a fixed finite arithmetic path in which that diagonal enters through subtractions of fixed products, each update is monotone in it. The last pivot comparison therefore has a cut. Locate adjacent failing and passing stored diagonals starting at the exact physical threshold. Add $c$ to their midpoint for the reduced path. The same sharp-radius formula applies with these two cuts under this fixed-path hypothesis. The adjacent failing and passing values are $L(T-\text{offset})$ and its successor at the recorded cut $T$, where the offset is zero or $c$. The neighbouring decisions are observations of the linked POTRF implementation. No such monotonicity is assumed for the eigensolver.

The third numerical route stores $M$, solves the interior system by LU, multiplies and subtracts, and mirrors the lower triangle. Its final two-by-two inertia is measured on the actual entries. The closed cut $T_S$ applies only to the once-rounded exact reduction.

For the broader electrical-network theory see [Dörfler and Bullo, Kron Reduction of Graphs with Applications to Electrical Networks](https://arxiv.org/abs/1102.2950).
