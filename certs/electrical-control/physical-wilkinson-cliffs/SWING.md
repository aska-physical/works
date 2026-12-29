# A double pole can be stable

Fix the rotational gauge. Linearising the sine coupling gives edge weights $K_{ij}\cos(\theta_i^*-\theta_j^*)$ in the reduced Laplacian $L$. Suppose $M,D,L$ are symmetric positive definite. Then

$$A=\begin{pmatrix}0&I\\-M^{-1}L&-M^{-1}D\end{pmatrix},\quad
\dot E=-\dot\theta^TD\dot\theta,\quad
2E=\dot\theta^TM\dot\theta+\theta^TL\theta.$$

For an eigenpair of the quadratic pencil, multiplication by the conjugate transpose of its displacement gives a scalar quadratic with strictly positive real mass, damping and stiffness. Both roots have negative real part. Euclidean amplification of the state can coexist with decay in energy.

A scalar mode requires a common invariant coordinate of the mass-normalised stiffness and damping, for instance with proportional damping. Pairing a bus damping entry with an unrelated stiffness eigenvalue can fail. For $M=I$, $D=\operatorname{diag}(2,4)$ and $L$ with diagonal 2 and off-diagonal −1, the lowest stiffness is 1. Yet $\det(I-D+L)=-2$, so −1 is absent.

## The exact perturbation

Write $k=\mu/m$, $\alpha=d/(2m)$, $A_c=\left(\begin{smallmatrix}0&1\\-\alpha^2&-2\alpha\end{smallmatrix}\right)$. At critical damping $k=\alpha^2$, $N=A_c+\alpha I$ is nonzero and $N^2=0$. For $K\ne0$ use the basis $T=[(1,-\alpha)^T,(0,K)^T]$. Reducing $k$ by $\varepsilon$ gives exactly

$$T^{-1}(A_c+\varepsilon e_{21})T=-\alpha I+K e_{12}+(\varepsilon/K)e_{21}.$$

For $c=\varepsilon/K$ the resolvent is
$$\frac{(z+\alpha)I+Ke_{12}+ce_{21}}{(z+\alpha)^2-Kc}.$$
The poles split as $-\alpha\pm\sqrt{Kc}$ and reach the imaginary axis at $Kc=\alpha^2$. For a discrete Jordan centre $1-\delta$ the positive crossing is $c=\delta^2/K$. Critical damping itself has strictly negative poles for $\alpha>0$. With a damping change $\Delta$ in $d/m$ at fixed stiffness, the roots become $-\alpha-\Delta/2\pm\sqrt{\alpha\Delta+\Delta^2/4}$. A perturbation tangent to $k=\alpha^2$ need never split the pole.

The exact propagator is $e^{-\alpha t}(I+tN)$. At $\alpha=4$, $t=1/4$ and initial state $(1,0)$ the velocity magnitude is $4/e>1$ despite asymptotic decay. The inequality already follows from $e<3$ by the factorial series. Loss of the positive stiffness mode at $k=0$ gives a zero root. With $k>0$, vanishing damping instead gives an imaginary pair.

## Three boundaries

For $h>0$ strict decay of the step matrix requires every amplification factor to have modulus below one. At the double pole the map is $R(-h\alpha)I+hR'(-h\alpha)N$. A unit-modulus factor with nonzero nilpotent coefficient gives linear growth of powers.

* Euler has $R(z)=1+z$. At critical damping $h\alpha<2$, in the underdamped case $h<2\alpha/k$, and in the overdamped case $h<2/(\alpha+\sqrt{\alpha^2-k})$. In the Jordan basis the Euler centre is $1-h\alpha$, shear $hK$, lower entry $hc$. The positive crossing again gives $Kc=\alpha^2$. A negative crossing can occur first for large steps.
* Classical RK4 has $R(z)=\sum_{j=0}^4 z^j/j!$. On the negative real axis use $0<h\alpha<r$ at critical damping, where $r$ is the unique positive zero of $r^3-4r^2+12r-24$. Its derivative is positive and $24R(-x)=(x^2-2x)^2+8(x-3/2)^2+6>0$. At other damping values the quadratic test below is exact without constructing the roots.
* Implicit midpoint has $R(z)=(1+z/2)/(1-z/2)$. The squared denominator exceeds the squared numerator by $-2\Re z$, so there is no finite step cliff in the open left half-plane in exact arithmetic.

For a real two-by-two step matrix $B$, put $s=\operatorname{tr} B$, $t=\det B$. Both roots are strictly inside the unit disk iff $1-t>0$ and $1+t>|s|$. This follows by mapping the disk to a half-plane or checking the conjugate and real pairs separately. Thus the same rational test applies to the exact method, the once-rounded entries and the exact dyadics read back from a numerical implementation. It classifies repeated application of the **fixed** map in exact arithmetic. Roundoff on a changing trajectory and nonlinear synchronisation require other tests.

## Where rounding enters

Set $m=\mu=1$ and vary $d$ about 2. With $u=2^{-p}$, every $d$ in $[2-u,2+2u]$ rounds to the critical value, both ties included. At $d=2$, the last strictly stable and first noncontracting representable steps for the exact functions are adjacent. Real steps rounded first switch at their midpoint, with the even endpoint taking the tie.

| Format | Euler pair | RK4 pair |
|---|---|---|
| binary16 | $2-2u,2$ | $713/256,1427/512$ |
| binary32 | $2-2u,2$ | $11682367/4194304,182537/65536$ |
| binary64 | $2-2u,2$ | $6271923527134733/2251799813685248,3135961763567367/1125899906842624$ |

The panel saves 16 predecessors, the upper endpoint and 16 successors. The bits in each row are the exact Jury verdicts in increasing step order. Once-rounding RK4 need not yield an interval. In binary32, `110110010010110100000000000000000` exhibits recoveries before the theoretical endpoint.

At $h=1$ and $k=1$ the midpoint map is
$$\frac1{5+2d}\begin{pmatrix}3+2d&4\\-4&3-2d\end{pmatrix}.$$
Each absolute entry $(a+bd)/(5+2d)$ is monotone in the tested range. Invert every format midpoint $m'$ by $d=(a-5m')/(2m'-b)$. Check each tie and the intervening intervals with the exact quadratic inequalities. Over $0<d\le32u$ the once-rounded map loses strict decay precisely for

* binary32, $d<3/53687090$,
* binary64, $d\le1/28823037615171174$,
* binary16, no such $d$.

For the native formula with each numerator and denominator computed separately, both binary32 and binary64 lose strict decay on the first 16 of 256 probes $d=ju/8$. At $0<d\le2u$ the denominator rounds to 5. The off-diagonal stays fixed and the two diagonal entries round symmetrically around 3 before division. Directly checking the two numerator pairs in this interval reproduces the loss. At larger $d$ the grid counts are observations. RK4 uses Horner evaluation with matrix products. Instruction order matters.

The general theory of oscillator Jordan chains and fractional-power perturbations is developed by [Chee, Maassen van den Brink and Young](https://arxiv.org/abs/math-ph/0206027).
