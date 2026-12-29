# From receptance to spindle speed

The eight results below concern small perturbations of a steady cut. The cutting force opposes the difference between the present displacement and the surface left one tooth period earlier. Assume a single oriented structural mode, positive stiffness $k$, positive specific cutting coefficient $K_s$, constant engagement and one delay $\tau$. The context and the limitations of a single direction are discussed by Altintas et al. in [Chatter Stability of Machining Operations](https://doi.org/10.1115/1.4047391), sections 2 and 3.

Write $m$ for the number of equally contributing active edges, $N_t$ for the total flute count and $S$ for spindle speed in rpm. Put $f_n=\omega_n/(2\pi)$ in Hz, $K=mK_s$, $q=Kb/k$ for depth $b\ge0$ and

$$
t=f_n\tau=\frac{60f_n}{N_t S},\qquad d=2\pi t,\qquad u=s/\omega_n.
$$

In these units the characteristic equation is

$$
F(u,q)=u^2+2\zeta u+1+q(1-e^{-du})=0.
$$

Stability means that all characteristic roots have negative real part. The results assume $0<\zeta<1$ except in the undamped case. [The algebra checker](algebra.py) expands 19 identities over the integers. The sign, monotonicity and root-counting arguments are given here. Numerical witnesses use rational inputs. The identities hold over the reals as well.

## Oriented receptance

At $u=ir$, put $r=\omega/\omega_n>0$, $x=r^2-1$, $y=2\zeta r$ and $D=x^2+y^2>0$. Multiplication by the complex conjugate gives

$$
G(i\omega)=\frac{1}{k(-x+iy)}=\frac{-x-iy}{kD}.
$$

The stored rational pair is checked by multiplying it back by $k(-x+iy)$ and requiring real part one and imaginary part zero.

## Sub-resonant obstruction

Since $-x=(1-r)(1+r)$ and $kD>0$, the real part of $G$ is negative exactly when $r>1$. A crossing requires $F(ir,q)=0$, hence

$$
(q-x)^2+y^2=q^2,\qquad P(r,q)=D-2qx=0.
$$

For $0<r\le1$ the margin $P$ is strictly positive for every $q\ge0$. The expression $-1/(2K\operatorname{Re}G)$ is negative below resonance and has no finite value at resonance. Neither case gives a positive critical depth. This restricts the frequency of a regenerative imaginary-axis crossing in the stated equation.

## Sharp all-speed floor

For $x>0$ the crossing gain and depth are

$$
q_c=\frac{D}{2x},\qquad b_{\lim}=\frac{kq_c}{K}=\frac{-1}{2K\operatorname{Re}G}.
$$

Using $y^2=4\zeta^2(1+x)$ gives the identity

$$
D-4\zeta(1+\zeta)x=(x-2\zeta)^2.
$$

Divide by $4k\zeta(1+\zeta)D$ to obtain the exact gap above the minimum real part. Divide instead by $2x$ for the gap in crossing gain. Both minima occur only at $r_*^2=1+2\zeta$, with

$$
\operatorname{Re}G_{\min}=-\frac{1}{4k\zeta(1+\zeta)},\qquad
q_* = 2\zeta(1+\zeta),\qquad b_{\min}=\frac{2k\zeta(1+\zeta)}{K}.
$$

The squared ratio is exact even when its square root is irrational. The phase construction below supplies a delay attaining the minimum. The root count then proves unconditional stability strictly below it. For the branch test, $P>0$ is equivalent to $2Kb(-\operatorname{Re}G)<1$. Zero is retained as a separate outcome.

## Phase branches

For $r\ne1$ the tangent of the receptance phase is $\operatorname{Im}G/\operatorname{Re}G=y/x$. At a positive-depth crossing, $\theta=dr$ must satisfy

$$
x=q(1-\cos\theta),\qquad y=-q\sin\theta.
$$

Substituting $q_c$ gives a rational point on the unit circle,

$$
\cos\theta=\frac{y^2-x^2}{D},\qquad \sin\theta=\frac{-2xy}{D}.
$$

The sine is negative. With $\alpha=\arctan(y/x)$ in $(0,\pi/2)$ all positive delays are indexed by $n=0,1,\ldots$,

$$
\theta_n=(2n+1)\pi+2\alpha,\quad
t_n(r)=\frac{n+1/2+\alpha/\pi}{r},\quad
S_n(r)=\frac{60f_n}{N_t t_n(r)}.
$$

The derivative of $y/x$ is $-2\zeta(1+r^2)/x^2<0$. Hence $t_n$ decreases strictly from $n+1$ to zero as $r$ runs from $1$ to infinity. Each branch has at most one crossing frequency at a given speed. If the returning vibration is exactly in phase, $e^{-i\theta}=1$ and the regenerative term vanishes at that frequency. A stable window also requires exclusion of crossings at other frequencies.

## Nyquist crossings

For $0\le q\le Q$ and $\operatorname{Re}u\ge0$ any root obeys

$$
|u|^2\le 2\zeta |u|+1+2Q
$$

because $|e^{-du}|\le1$. A sufficiently large right half-disc therefore contains every possible unstable root throughout the gain sweep. At zero gain the quadratic is stable, and $F(0,q)=1$. By the argument principle the number of right-half-plane roots can change only through the imaginary axis. Equivalently, the Nyquist curve of $q(1-e^{-du})/(u^2+2\zeta u+1)$ must pass through $-1$ for its winding number to change.

At a crossing write $F_u=A+iB$, where $A=2\zeta+d(q-x)$ and $B=2r+dy>0$. The root is simple. Implicit differentiation at fixed delay gives

$$
\operatorname{Re}\frac{du}{dq}=\frac{yB-xA}{q(A^2+B^2)},\qquad
yB-xA=2\zeta(r^2+1)+\frac{dD}{2}>0,
$$

using $2qx=D$. All crossings move towards instability as gain increases. For any bounded gain only finitely many indices occur since $r^2\le1+2Q$ and $n+1/2<tr$. The critical gain at fixed speed is therefore the least phase-matched $q_c$. Simultaneous crossings add unstable pairs. Equality at the first crossing is marginal.

## Spindle pockets

For $q\ge q_*$ put $C=q-2\zeta^2$. Completing the square gives

$$
P=(x-C)^2-(C^2-4\zeta^2),\quad
C^2-4\zeta^2=(q-q_*)[q+2\zeta(1-\zeta)].
$$

The frequencies capable of crossing at or below $q$ fill the closed interval $[r_-,r_+]$, where

$$
r_\pm=\sqrt{1+C\pm\sqrt{C^2-4\zeta^2}}.
$$

Both exceed one because $C\ge2\zeta>0$. Branch $n$ excludes the closed rpm band $[S_n(r_-),S_n(r_+)]$ from strict stability. Its interior is unstable and endpoints may also lie inside other bands. At the floor each band degenerates to a point.

For a specified speed, define $H(r)=tr-1/2-\alpha(r)/\pi$. It increases strictly. A non-negative integer strictly between $H(r_-)$ and $H(r_+)$ certifies instability. Absence of such an integer even in the closed interval certifies stability. The implementation uses inner and outer rational bounds and returns `boundary unresolved` if neither test succeeds. It needs no cut-off on the lobe index.

### A complete speed interval

Take $f_n=1000$, $N_t=4$, $m=2$, $k=16384$, $K_s=2048$, $\zeta=401/80400$ and $b=4/5$ mm. Thus $q=1/5$, $b_{\min}=32401201/808020000$ mm and $b/b_{\min}=646416000/32401201$.

Every crossing up to this gain requires $x<2q$ since $y>0$. Thus $1<r<6/5$. For $n=0$ we must have $t<1$. For $n\ge1$ we must have $t>(3/2)/(6/5)=5/4$. The whole interval $1\le t\le5/4$ is therefore stable, or **12,000 through 15,000 rpm**.

To check both flanks take $r=201/200$. Then $x=y=401/40000$, so $\theta_n/(2\pi)=n+3/4$ and $q_c=x<1/5$. The exact speeds at $n=0,1$ are 20,100 and $60300/7$ rpm respectively. Each is unstable at the specified depth. [The saved example](data/pocket.json) also brackets the first four bands. Bands need not be disjoint.

## Undamped collapse

At $\zeta=0$ the receptance has a pole at $r=1$. For $r>1$, $q_c=x/2$ has infimum zero as $r$ decreases towards one. It never attains that value on this branch.

There is also an actual instability at arbitrarily small positive depth. Fix $d=3\pi/2$. At $q=0$ the root $u=i$ is simple with $\operatorname{Re}(du/dq)=-\sin(d)/2=1/2$. It enters the right half-plane. For positive gain $r=1$ would require $d$ to be a multiple of $2\pi$, excluded here. Every other possible crossing has $r>1$ and the derivative numerator $dD/2>0$. The same root bound applies, so this delay is unstable at every positive gain. At delays $2\pi n$ the original equation retains the neutral pair $u=\pm i$. The damped classifier consequently requires strictly positive damping.

## Active tooth scaling

With equal, coherent directional contributions the effective coefficient is $K=mK_s$. The characteristic equation depends on depth through $mK_s b/k$. At fixed delay, multiplying $m$ by an integer divides the branch depth and the floor by that integer. If every flute contributes equally then $m=N_t$. Separately, changing $N_t$ changes the tooth delay at fixed rpm. The inverse-depth rule alone cannot compare different tooth periods or time-varying immersion.

## Rational enclosures

The generator brackets square roots by rounding integer square roots outwards. For the angles it reduces arguments to $[0,1/2]$ using complementary angles and subtraction from $\pi/4$. Consecutive partial sums of the alternating arctangent series bracket the value. The same bounds applied to $\pi=16\arctan(1/5)-4\arctan(1/239)$ enclose the constant.

The independent check uses $\pi/4=\arctan(1/2)+\arctan(1/3)$. For $0\le v\le1$, expand $v/(1+v^2s^2)$ in powers of $v^2(1-s^2)/(1+v^2)$ and integrate from zero to one. Term ratios are at most one half. Twice the first omitted term bounds the remaining positive tail. Both recurrences round outwards on a binary integer scale. The verifier checks root signs, phase, speed and outward enclosure of every quoted band edge.

## Two binary32 decision reversals

The [rounding traces](data/binary32.json) use $k=16384$, $K_s=2048$, $m=1$ and $\zeta=1/256$. Inputs are exactly representable. Round each operation separately to nearest with ties to even. The cleared margin is $M=kD-2K_s b x$.

| $r$ | $b$ in mm | Exact $M$ | Only the denominator rounded through the trace | Full binary32 test ratio |
| --- | --- | --- | --- | --- |
| $2051/2048$ | $12783409/134217728$ | $-4153/137438953472$ | $1863/137438953472$ | $16777215/16777216$ |
| $2057/2048$ | $265057/4194304$ | $211/4294967296$ | $-433/4294967296$ | $8388609/8388608$ |

The first rounded test accepts an unstable depth. The second rejects a stable one. Each witness uses the exact phase-matched speed on branch zero, enclosed in the record. At either speed $t<1$, so a higher branch would require $r>3/2$ and hence $q_c>5/8$, well above the tested gain. Both verdicts therefore apply to the whole delay equation at those speeds. The verifier checks representability and both rounding midpoints at every step. No hardware floating-point evaluation enters these decisions.
