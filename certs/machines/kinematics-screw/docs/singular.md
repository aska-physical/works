# Singularities of a serial arm and a parallel platform

All coordinates refer to the fixed world frame. Angles are encoded by
$t=\tan(\theta/2)$, with $(c,s)=((1-t^2)/(1+t^2),2t/(1+t^2))$.
A spatial twist $(\omega,v)$ gives the velocity $v+\omega\times p$ at $p$.
Its dual row has entries $(\tau,f)$ so that ordinary matrix multiplication
computes virtual power. Swap the two triples to recover wrench coordinates
$(f,\tau)$.

## Six revolutes with a spherical wrist

The tool frame is at the wrist center. Right-handed local rotations and
translations compose in this order.

$$
R_z(\theta_1) T_z(2)
R_y(\theta_2) T_x(3)
R_y(\theta_3) T_x(4)
R_z(\theta_4) R_y(\theta_5) R_z(\theta_6).
$$

The Jacobian $J$ has columns $(a_i,p_i\times a_i)$ for each world axis
$a_i$ through $p_i$. Python propagates the frames in order. C constructs
the radial, elbow and wrist bases directly. Both check the full tool pose,
including the final rotation, which leaves the last joint axis unchanged.

The signed radial coordinate of the wrist is
$r=3\cos\theta_2+4\cos(\theta_2+\theta_3)$.
Expressing the lower rows of $J$ as velocities at the wrist center
preserves the determinant and makes the last three columns zero in those rows.
The lower left block has determinant $12r\sin\theta_3$ and the upper right
wrist block has determinant $-\sin\theta_5$. Exchanging the two triples of
rows changes sign. Thus

$$
\det J=12r\sin\theta_3\sin\theta_5.
$$

| Kind | Poses | Geometry | Exact rank |
| --- | ---: | --- | ---: |
| 0 | 3 | Regular, all three factors nonzero | 6 |
| 1 | 2 | Aligned wrist axes at $\theta_5=0$ | 5 |
| 2 | 2 | Straight elbow at $\theta_3=0$ | 5 |
| 3 | 2 | Wrist on the base axis at $(0,0,7)$ | 5 |

The samples isolate one vanishing factor at a time. For example, the first
wrist singularity has right null vector $(0,0,0,-1,0,1)$ and reciprocal
row $(-2,3/2,0,3/4,1,0)$. The right vector gives a joint motion with zero
tool twist. The reciprocal row gives a wrench producing no joint torques.

Run `python3 -I -B python/drift.py` for an optional numerical illustration.
With $t_3=t_5=-1$, changing $t_2$ from $-1/3$ to $-1/3+2^{-60}$
moves the arm off the overhead singularity. Both values round to the same
binary64 input. The script compares the factored determinant in each arithmetic
and is independent of certificate verification.

## Six distinct attachments on each plate

The base points in cyclic order are $(5,0),(3,4),(-3,4),(-5,0),(-3,-4),(3,-4)$,
all at height zero. For base point $b_i$, beginning at $i=0$, the corresponding
local top point is $(13/5) R_z((-1)^i\alpha)b_i$ with
$(\cos\alpha,\sin\alpha)=(12/13,5/13)$. Rotate the top by yaw $\phi$
and translate it upward by 6 to get $p_i$. Python constructs the anchors
from these rotations. C stores the resulting local rational points.

Let $f_i=p_i-b_i$. Column $i$ of $G$ is $(b_i\times f_i,f_i)$.
Using unnormalized leg directions keeps the coordinates rational.
$G^\top\xi$ is the vector of derivatives of the half squared leg lengths.
Each leg has nonzero length, so these derivatives vanish exactly when all
six length rates vanish.

The moment about $z$ is $60\sin\phi+(-1)^i25\cos\phi$.
Subtract $10\sin\phi$ times the vertical force row from this moment row.
The remaining yaw dependence there is a factor of $\cos\phi$.
The two horizontal moment rows are $(6b_{iy},-6b_{ix})$, so row additions
can replace the horizontal leg directions by the horizontal top coordinates.
Rotating those two rows back by $-\phi$ preserves the determinant and
eliminates the remaining yaw dependence. Hence
$\det G=(\det G(0))\cos\phi=-176947200\cos\phi$.

At the two quarter turns, rank falls to five. The uncontrollable twist
$(0,0,1,0,0,-10\sin\phi)$ pairs to zero with every leg. The self-stress
$(-6/5,1,-1,6/5,-1,1)$ also gives zero resultant wrench in both poses.
These are instantaneous statements.

## Record layout

Matrices use row-major order. Each record ends with the matrix $M$, its
determinant, a six-vector $u$ and a six-vector $w$.

| Tag | Fields preceding the matrix | Matrix | Total rational fields |
| --- | --- | --- | ---: |
| `arm` | Kind, six half-angle tangents, $3\times4$ tool pose $[R\mid p]$ | $J$ | 68 |
| `platform` | Kind (0 regular, 1 singular), yaw half-angle tangent | $G$ | 51 |

Regular records verify both inverse products and $u=M^{-1}w$ with
$w=(1,2,-1,-2,3,4)$. This gives joint velocities for the arm and leg
multipliers for the platform. Singular records verify $Mu=0$ and
$M^\top w=0$ with both witnesses nonzero. In every case Bareiss elimination
checks the determinant against both the record and the geometric formula.
Row reduction computes the rank independently.
