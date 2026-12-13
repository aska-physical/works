# Certificate derivations

All material parameters are positive in consistent units. The normal control
sets the superfluid density to zero. Charge denotes a magnitude. The symbols
$h$ and $h_{\rm P}$ distinguish the mesh spacing from Planck's constant.
The checks concern the stated effective equations. The finite files exercise
the identities below at rational inputs.

## Symmetric slab

Set $v=\lambda_L^{-2}=\mu_0 n_s q^2/m$ and $\alpha=h^2 v$. When $v>0$,
the characteristic equation $r^2-(2+\alpha)r+1=0$ has reciprocal
positive roots. The data select rational $0<r<1$ and enforce
$(1-r)^2=\alpha r$. Both geometric modes solve the interior stencil, so

$$
B_j=B_0\frac{r^j+r^{N-j}}{1+r^N},\qquad
J_j=\frac{B_j-B_{j+1}}{\mu_0 h}.
$$

The field has the prescribed values on both faces. For the difference $w$
between two solutions with the same endpoints, multiply the cleared stencil
by $w_j$ and sum over the interior. Summation by parts gives

$$
\sum_{j=0}^{N-1}(w_{j+1}-w_j)^2+\alpha\sum_{j=1}^{N-1}w_j^2=0.
$$

Thus the field is unique even at $\alpha=0$. At zero density it is constant
and all edge currents vanish. For $v>0$ the interior deficit is positive
because $1+r^N-r^j-r^{N-j}=(1-r^j)(1-r^{N-j})$. Reflection gives
$J_{N-1-j}=-J_j$, and $h\sum J_j=(B_0-B_N)/\mu_0=0$.

### Flux and the mesh

Divide the trapezoidal flux per unit width by $NhB_0$. Also form the ratio of
the sums over interior nodes to the same sums in the normal slab. For $N\ge2$
geometric summation gives

$$
R_N=\frac{1+r}{N(1-r)}\frac{1-r^N}{1+r^N},\qquad
M_N=\frac{N R_N-1}{N-1}
=\frac{2r(1-r^{N-1})}{(N-1)(1-r)(1+r^N)}.
$$

The fields `ratio` and `interior` store $R_N$ and $M_N$. Both are strictly
between zero and one for $v>0$ and equal one for $v=0$. At fixed $r$,
clearing positive factors from $R_N-R_{N+1}$ gives

$$
(N+1)(1-r^N)(1+r^{N+1})-N(1-r^{N+1})(1+r^N)
=(1-r)\sum_{k=1}^N r^{N-k}(1-r^k)^2>0.
$$

For $M_N-M_{N+1}$ put $m=N-1$. The corresponding identity is

$$
(m+1)(1-r^m)(1+r^{m+2})-m(1-r^{m+1})(1+r^{m+1})
=\frac{1-r^2}{2}\sum_{k=0}^m(r^k-r^{m-k})^2>0.
$$

Both identities follow by expanding the squares and summing the geometric
series. The verifier checks both sides as well as the two next-size values.
Writing $L=Nh$, the bounds are

$$
R_N^2 < \left(\frac{1+r}{N(1-r)}\right)^2
=\frac1{N^2}+\frac{4\lambda_L^2}{L^2},\qquad
M_N^2 < \frac{16\lambda_L^2}{L^2}.
$$

The second bound follows from $N/(N-1)\le2$ and $\alpha=(1-r)^2/r$.
Both ratios vanish as cells are added at fixed $h,\lambda_L$. For a varying
mesh, $L/\lambda_L\to\infty$ suffices for $M_N$. The trapezoidal endpoints
retain weight $1/N$, so its limit also needs $N\to\infty$.

## Critical fields and interface energy

Use the single-component isotropic bulk Ginzburg–Landau (GL) relations
$\kappa^2=\lambda_L^2/\xi^2$ and $H_{c2}=\sqrt{2}\kappa H_c$.
The columns `hc2` and `upper2` mean $H_c^2$ and $H_{c2}^2$, respectively.

$$
\frac{H_{c2}^2}{H_c^2}=2\kappa^2,\qquad
H_c^2-H_{c2}^2=\frac{\xi^2-2\lambda_L^2}{\xi^2}H_c^2.
$$

Since both fields are positive, a positive gap excludes any interval
$H_c < H < H_{c2}$. This is the Type-I obstruction in the bulk GL phase
diagram, with first-order loss of the Meissner phase. Equality collapses the
interval. On the Type-II side the gap is negative and this interval lies
in the mixed phase. The field ordering uses the GL interpretation of the
upper instability. It does not prove a particular Abrikosov lattice geometry
or exclude metastable vortices in a finite sample. See the
[critical-field derivation, §§1.5.4–5](https://courses.physics.ucsd.edu/2014/Spring/physics239/LECTURES/CH01.pdf#page=27).

### Planar Bogomol'nyi boundary

Take the interface at $H_c$ with the superconducting phase on the left.
In units of $\sqrt{2}\lambda_L$ use order-parameter amplitude $f$, tangential
vector potential $a$, field $b=a'$ in units of $H_c$, and $y=1/(2\kappa^2)$.
Up to a positive overall scale, the excess Gibbs density satisfies

$$
\begin{aligned}
g &= y(f')^2+a^2 f^2+\tfrac12(1-f^2)^2+\tfrac12 b^2-b,\\
g+(af^2)' &= (f'+af)^2+\tfrac12(b+f^2-1)^2+(y-1)(f')^2.
\end{aligned}
$$

`verify_limits.py` checks twice this identity on a tensor grid of 270 integer
points. The degrees in $(f,f',a,b,y)$ are bounded by $(4,2,2,2,1)$.
Successive univariate interpolation proves equality of the polynomials.
The integrated derivative vanishes for walls with $af^2\to0$ at both ends.

* At $y=1$ the first-order equations $f'=-af$ and $a'=1-f^2$ attain zero
  energy. The positive branch $a^2=f^2-1-2\log f$ gives this wall by
  separation. The integral of $1/(fa)$ diverges at both $f=0$ and $f=1$,
  while $\int_0^1 fa\,df$ is finite and positive. These yield the two
  asymptotic phases and a finite nonzero $\int(f')^2\,dx$.
* For $y<1$ that same trial wall has strictly negative energy.
* For $y>1$ every connecting profile costs positive energy. A uniform lower
  bound follows by choosing a transit from $f=3/4$ to $1/4$ inside that
  range. For length at most one, Cauchy–Schwarz gives $E=\int g\,dx\ge
  (y-1)/4$. Otherwise take a unit subinterval, put $w(t)=\min(t,1-t)$
  and $e=a'+f^2-1$. Integrate by parts and use $a=((f'+af)-f')/f$.

$$
\frac7{64}\le\int_0^1 w(1-f^2)\,dt
=-\int_0^1(w'a+we)\,dt
\le\sqrt{E\left(16+\frac{16}{y-1}+\frac16\right)}.
$$

Here $\int (w')^2=1$ and $\int w^2=1/12$. The sign change is therefore
at $2\kappa^2=1$. The analytical wall argument complements the machine
check of the local polynomial. See also the
[discussion of the dual point](https://arxiv.org/pdf/cond-mat/0112413#page=24).

### Lower field

In SI conventions a straight, singly quantized vortex with line energy
$\epsilon_1$ has Gibbs increment per unit length $\epsilon_1-H\Phi_0$.
Thus $H_{c1}/H_c=\epsilon_1/(\Phi_0 H_c)$. The examples supply $\epsilon_1$
and record the ratio and its square. The increment is exactly zero at entry,
positive at half that field and negative at three halves in this linear
balance. Those probes test the balance alone. The line energy is an
independent input here. A logarithmic large-$\kappa$ approximation would
not give an exact general lower-field law. The
[isolated-vortex calculation](https://www.phys.ufl.edu/~pjh/teaching/phy7097/Notes/Muttalib_lectures_Sept_22_and_24.pdf#page=12)
uses Gaussian units, where the field-work term contains an extra $1/(4\pi)$.

## Fluxoid and Little–Parks branches

On a loop with nonzero order parameter, single-valuedness requires a phase
change $2\pi n$ with $n\in\mathbb Z$. For constant $n_s$ and the chosen
orientation, integrate the gauge-invariant current relation

$$
\frac{m}{n_s q}J_s=\frac{h_{\rm P}}{2\pi}\nabla\theta-qA
\quad\Longrightarrow\quad
\Phi+\frac{m}{n_s q^2}\oint J_s\cdot d\ell=n\Phi_0,\qquad
\Phi_0=h_{\rm P}/q.
$$

The current term permits nonintegral magnetic flux in units of $\Phi_0$.
For a uniform thin ring with fixed applied $f=\Phi/\Phi_0$, the kinetic
branches are $E_0(n-f)^2$. The recorded winding `n` can be any branch.
The indices `lo` and `hi` describe the minimizing branches. The verifier
compares both with the two exterior neighbors. Convexity excludes all
farther integers. The nearest distance is at most $1/2$, so the minimum
lies in $[0,E_0/4]$. The upper endpoint occurs exactly at half-integers,
with two minimizers. Replacing $(n,f)$ by $(n+k,f+k)$ for any integer $k$
preserves every branch energy after relabeling.

## Junction phase, energy and voltage

Set $q=2e$. For $t=\tan(\phi/2)$ rational, the coordinates

$$
c=\frac{1-t^2}{1+t^2},\qquad s=\frac{2t}{1+t^2}
$$

satisfy $c^2+s^2=1$, $c+ts=1$ and $s=t(1+c)$. Differentiating the last
two equations with $dt/d\phi=(1+t^2)/2$ gives $dc/d\phi=-s$ and
$ds/d\phi=c$. The native projective pairs also cover $(-1,0)$.
The coordinates are rational even when the angle in radians is irrational.

Let $F=\Phi_0/(2\pi)$ and $E_J=F I_c$. The physical current and potential
are $I=I_c s$ and $U=E_J(1-c)-F I_b\phi$. The file stores `ej` $=E_J/F$,
`u0` $=I_c(1-c)$ and `tilt` $=-I_b$. This represents the unwrapped
potential as $U/F=I_c(1-c)-I_b\phi$. Its derivative in these units is
$I-I_b$. The derivative of its periodic part in physical units is $E_J s$.
Keeping the linear term symbolic preserves the change in potential over
a full turn.

A static phase requires $\sin\phi=I_b/I_c$, hence
$\cos^2\phi=1-(I_b/I_c)^2$. For $|I_b|\le I_c$ this gives real circle
points with cosine equal to either signed square root, coincident at
threshold. For $|I_b|>I_c$ the required square is negative. This rules out
all real static phases, including those outside the rational sample.

With a positive ohmic shunt $R$ and zero capacitance and noise, current
balance gives $V=R(I_b-I_c s)$. For a constant overcritical bias, $V$ has
the sign of $I_b$ and $|V|\ge R(|I_b|-I_c)>0$ at every phase. Thus the phase
runs monotonically by $\dot\phi/(2\pi)=V/\Phi_0$. The verifier uses $R=1$
for this bound. Separately, the `voltage` field is an independent constant
voltage probe for the signed rate $f_J=2eV/h_{\rm P}$ in cycles per unit
time. The oscillation frequency is $|f_J|$. For varying voltage the average
phase rate uses the average voltage. See the
[shunted junction equations](https://web.pa.msu.edu/people/edmunds/SQUID_Controller/References/sq_hb.pdf#page=50).

## DC SQUID with negligible loop inductance

Write $\phi_1=A+D$, $\phi_2=A-D$ with $2D=2\pi\Phi/\Phi_0$ modulo
$2\pi$. Inputs `a,d` parameterize $A,D$ separately by the rational chart.
For critical currents $i_1,i_2>0$ the sum is

$$
I=(i_1+i_2)\cos D\sin A+(i_1-i_2)\sin D\cos A.
$$

The two coefficients form a vector. Its norm is the maximum over the real
mean phase by Cauchy–Schwarz, attained by aligning $(\sin A,\cos A)$ with
that vector when nonzero. If it vanishes all currents cancel. Equivalently
the squared norm is the sum of the squares of the weighted sine and cosine
components of the two junction phasors. The verifier uses both forms.

$$
I_{\rm peak}^2=i_1^2+i_2^2+2i_1i_2\cos(2D)
=(i_1-i_2)^2+4i_1i_2\cos^2 D.
$$

For equal currents this gives $I=2I_c\sin A\cos D$ and the squared peak
$4I_c^2\cos^2(\pi\Phi/\Phi_0)$. Integer flux gives the constructive maximum.
At half-integer flux the two sines are opposites, so equal junctions cancel
at every mean phase. Unequal junctions retain a strictly positive squared
peak $(i_1-i_2)^2$ there. The difference from the integer-flux squared peak
is $4i_1i_2$. This is a statement about the envelope over $A$. A particular
instantaneous current can still vanish. See the
[DC SQUID lecture](https://ocw.mit.edu/courses/6-763-applied-superconductivity-fall-2005/resources/lecture14/).

## Binary32 at the static threshold

For exact inputs $I_b,I_c$ and offset $B$, write $\operatorname{fl}$ for
binary32 rounding to nearest with ties to even. The simulated acquisition and
margin use one rounding at each step.

$$
u=\operatorname{fl}(B+I_b),\quad
v=\operatorname{fl}(u-B),\quad
z=\operatorname{fl}(v/\operatorname{fl}(I_c)),\quad
w=\operatorname{fl}(1-\operatorname{fl}(z^2)).
$$

With $\delta=\pm10^{-5}$, take $I_b=(1+\delta)I_c$. The exact margins in
minus, plus order are $199999/10^{10}$ and $-200001/10^{10}$.
The table gives the binary32 words for $w$ in hexadecimal.

| $B$ | $I_c$ | Minus | Plus | Outcome |
| ---: | ---: | --- | --- | --- |
| 0 | $1$ | `37a80000` | `b7a80000` | Both signs correct |
| 1024 | $1$ | `00000000` | `00000000` | Offset masks the difference |
| 1024 | $1+\delta$ | `b7a80000` | `37a80000` | Both signs reversed |
| 0 | $2^{-140}$ | `00000000` | `00000000` | Subnormal currents coincide |

In the offset cases the total rounds to 1025 and subtraction gives 1.
The critical current is read independently. In the subnormal cases the
currents round to the same nonzero value. These zero results need no
hardware flush-to-zero mode. Direct ratio rounding reaches 1 throughout
$[1-2^{-25},1+2^{-24}]$, including both ties. Cases at $1\pm10^{-8}$,
both endpoints and points just outside exercise this asymmetric cell.

The producer uses binary packing. The independent checker decodes each
recorded word as an exact dyadic rational. It compares its distance from
the exact operation on the last rounded operands against both neighboring
magnitudes and checks the low bit at ties. No floating-point comparison
determines the reference classification.
