# Four-bar conventions and witnesses

## Planar closure

A `planar` record gives the class, rank, four cyclic lengths and four
coordinate pairs. The ground link runs from the last pin to the origin.
Every squared edge length is checked. With the ground fixed, differentiating
the sum of directed edges gives a two-row Jacobian. Its three columns are
$(-e_y,e_x)$ for the moving edges $e$.

Write $s,p,q,\ell$ for the sorted lengths. When $s+\ell<p+q$, the
class depends on the position of the shortest bar.

| Code | Condition | Mechanism |
| --- | --- | --- |
| 1 | Shortest adjacent to ground, strict Grashof | Crank-rocker |
| 2 | Shortest fixed, strict Grashof | Double-crank (drag-link) |
| 3 | Shortest opposite ground, strict Grashof | Double-rocker |
| 4 | $s+\ell=p+q$ | Change-point |
| 5 | $s+\ell>p+q$ | Triple-rocker |

For lengths $(5,17,15,27)$, the moving pins $(3,4),(18,12)$ give rank
two. Moving them to $(-5,0),(12,0)$ preserves all lengths and drops the
rank to one. The equality of lengths alone does not force every pose
of that linkage to be singular.

## Bennett loop

The `bennett` and `broken` records contain, in order,

- joint half-angle tangents $u,v$ and skew half-angle tangents $t_1,t_2$,
- alternating lengths $a,b$, nominal mobility, screw rank and angular minor,
- two joint angle derivatives with respect to $u$ and three components
  of the final translation.

The acute line skews have $t_1=1/3$ and $t_2=1/2$. Their sine and cosine
pairs are $(3/5,4/5)$ and $(4/5,3/5)$. The lengths $(3,4)$ give equal
sine-to-length ratios $1/5$. Axis orientation matters when lifting these
unoriented line skews to directed Denavit–Hartenberg twists. Use

$$
T(\theta,L,\beta) = R_z(\theta)\,T_x(L)\,R_x(\beta),\qquad
F = T(\theta_1,a,\alpha_1-\pi)\,T(\theta_2,b,\alpha_2).
$$

The full loop is $F^2$. The scalar of the rotation quaternion of $F$ is
proportional to $t_1(1-uv)+t_2(1+uv)$, by multiplying the four axial
rotation quaternions. Thus $F$ rotates by a half-turn when

$$
uv = \frac{\sin((\alpha_1+\alpha_2)/2)}{\sin((\alpha_1-\alpha_2)/2)}
= \frac{t_1+t_2}{t_1-t_2} = -5.
$$

The verifiers use only rational matrices to check both the rotation and
the translation of $F^2$. Substitution of $v=-5/u$ gives each link matrix
a common denominator of $1+u^2$ or $25+u^2$, with numerators of degree at
most two. Multiplying $F^2-I$ by $(1+u^2)^2(25+u^2)^2$ therefore gives
polynomials of degree at most eight. Every entry vanishes at all sixteen
distinct values $\pm\{1/3,1/2,1,3/2,2,3,4,5\}$ in the corpus. This proves
closure throughout the real family for finite $u\ne0$.

Each prefix frame gives a joint direction $z$ and origin $p$, hence the
spatial Jacobian column $(z,p\times z)$. Removing the first rotation
from the angular rows leaves the first direction vertical, the second
with $y$ component $3/5$ and zero $x$ component, and the third with $x$
component $(4/5)\sin\theta_2$. The first three angular columns thus
have determinant $-12\sin\theta_2/25\ne0$. Differentiating closure gives a
nonzero null vector $(r,s,r,s)$, with $r=2/(1+u^2)$ and $s=10/(25+u^2)$.
Both the minor and null vector are checked directly, alongside the full
rank computation. The rank is three and the curve realizes the one
available degree of freedom. The generic count $6(4-1)-5(4)=-2$ assumes
independent constraints, which fail here.

At $u=1$, changing the common length $b$ of links two and four to
$4001/1000$ breaks the sine ratio while preserving opposite lengths.
The end rotation remains the identity, the end translation is
$(9,-12,3)/13000$, and the open chain has rank four.
