# Rigid motions and screw systems

Quaternions are scalar first. A motor is the eight coordinates of
$r+\varepsilon d$ in that order, with $\varepsilon^2=0$. A point is a
column vector and the rightmost factor acts first.

## Unit motors

The `group` fields are three input motors $A,B,C$, the eight coordinates
of $AB$, and the row-major $4\times4$ matrix of $ABC$.
Hamilton multiplication extends by bilinearity,

$$
(r,d)(s,e)=(rs,re+ds).
$$

The unit equations are $r\cdot r=1$ and $r\cdot d=0$. The latter is the
Study quadric condition. The Klein quadric for spatial lines has a related
bilinear equation in six coordinates. Conjugating the two quaternions
individually gives $A^*$, and $AA^*=A^*A=(r\cdot r,2r\cdot d)$ in
real and dual scalar coordinates. Since conjugation reverses products,
$(AB)(AB)^*=A(BB^*)A^*=1$. The verifiers also check both unit equations
on the products and associativity on all $8^3$ algebra basis triples.
Trilinearity extends the latter check to the whole algebra.

For a unit motor, $2dr^*$ is pure and gives translation $t$. The rotation
of a pure vector $p$ is $rpr^*$. The dual part of a product gives
$t_{AB}=t_A+R_A t_B$. The verifiers check composition against homogeneous
matrices, both inverse products, and invariance under changing both signs.
Python forms $R=I+2(r_0K+K^2)$ for $K=[\operatorname{Im}r]_\times$.
C conjugates three basis vectors. For $r_0\ne0$, Python inverts the
Cayley denominator directly and C checks

$$
R(I-K/r_0)=I+K/r_0,\qquad \det(I-K/r_0)\ne0.
$$

A half turn has $r_0=0$ and $\det(I+R)=0$. That case is tested separately.
The real spin cover restricts to a two-to-one map **onto its rational-unit
image**. For example, the quarter turn about $z$ has rational matrix
entries but would require $r_0^2=1/2$. The rational matrix calculations for
mechanisms do not require a rational unit lift.

## Chasles decomposition and powers

The `screw` fields are a unit direction $u$, closest axis point $p$,
quarter-angle tangent $s$, axial travel $l$, integer $k$, and motors
$B,B^k,B^3$. Here $\theta=4\arctan s$ and $0<s\le1/5$. The rotor of
$B$ is $((1-s^2)/(1+s^2),\,2su/(1+s^2))$.

For a nonidentity rotation the verifiers prove $\operatorname{rank}(I-R)=2$,
$Ru=u$, $l=u\cdot t$ and $u\cdot p=0$. With $b=t-lu$, the axis equation
is $(I-R)p=b$. Python solves $(I-R+uu^\top)p=b$. C recovers

$$
p=\tfrac12\big(b+\cot(\theta/2)\,u\times b\big)
$$

using the rotor scalar divided by its signed axial component. Both verify
$Rp+t=p+lu$. The rank fixes the direction up to sign and the perpendicular
condition fixes the foot. A pure translation has an entire family of
parallel axes. The identity fixes all points.

The exact finite pitch per radian is the symbolic ratio $l/(4\arctan s)$.
Storing $l$ and $s$ avoids rounding the angle. The translation after $k$
steps is $(I-R^k)p+klu$ by telescoping, valid also for negative $k$.
The endpoint $B^3$ uses the short arc since $12\arctan s<\pi$.
ScLERP from the identity to this endpoint at $k/3$ gives $B^k$
for $k=0,1,2,3$. The other samples extrapolate. Every nonzero sample
undergoes a fresh axis extraction. At $k=0$ the check is identity.

## Instantaneous motion

A `line` record holds a twist $(\omega,v)$, a wrench $(f,\tau)$,
pitch, a line flag and virtual power. For $\omega\ne0$ the pitch
$h=\omega\cdot v/(\omega\cdot\omega)$ is rational. The zero-pitch
condition $\omega\cdot v=0$ gives a Plücker line. Translation twists
appear in the joint systems and require no division by zero.

In a `ball` record the label and dimension $r$ precede $r$ twist rows
and $6-r$ wrench rows. Form a matrix of rows $(v,\omega)$ so the
ordinary product with $(f,\tau)$ computes $v\cdot f+\omega\cdot\tau$.
Gauss–Jordan reduction selects free columns in increasing order. The
verifiers reconstruct that nullspace basis, check both ranks and check
every pairing. Linearity proves zero power for every combination, so
these reaction wrenches balance loads in their span without generalized
joint effort.

Write $R_i=(e_i,P\times e_i)$ and $T_i=(0,e_i)$ with $P=(1,-2,3)$.

| Label | Twist basis | Constraint dimension |
| --- | --- | ---: |
| 1 | Revolute $R_z$ | 5 |
| 2 | Prismatic $T_z$ | 5 |
| 3 | Helical $R_z+(2/3)T_z$ | 5 |
| 4 | Cylindrical $R_z,T_z$ | 4 |
| 5 | Spherical $R_x,R_y,R_z$ | 3 |
| 6 | Spherical basis plus $T_x$ | 2 |
| 7 | Spherical basis plus $T_x,T_y$ | 1 |

Finally `lie` gives three twists $a,b,c$, then $[a,b]$ and $[c,[a,b]]$.
The bracket is $(\omega_a\times\omega_b,\omega_a\times v_b-\omega_b\times v_a)$.
Besides these witnesses the verifiers test antisymmetry and the Jacobi sum
on every ordered basis triple in dimension six. Bilinearity and trilinearity
extend these identities to all rational twists.
