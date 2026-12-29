# Bar frameworks and Kagome winding

A frame record fixes a geometry, a pin set and a boundary condition. Periodic
ranks refer to displacements repeated in every cell with the lattice vectors
held fixed. This is the Bloch point $\Gamma$. Rigid translations contribute
to the nullity. A pin fixes one scalar displacement component.

| ID | Cell | $dV$ | Pins | Bars | Rank | $N_0$ | $N_s$ |
|---|---|---:|---:|---:|---:|---:|---:|
| 1 | Pinned square | 8 | 3 | 4 | 4 | 1 | 0 |
| 2 | One diagonal | 8 | 3 | 5 | 5 | 0 | 0 |
| 3 | Both diagonals, no joint at the crossing | 8 | 3 | 6 | 5 | 0 | 1 |
| 4 | Periodic two-by-two square grid | 8 | 0 | 8 | 4 | 4 | 4 |
| 5 | Regular Kagome | 6 | 0 | 6 | 3 | 3 | 3 |
| 6 | Twisted Kagome | 6 | 0 | 6 | 4 | 2 | 2 |
| 7 | Periodic re-entrant honeycomb | 4 | 0 | 3 | 2 | 2 | 1 |
| 8 | Pinned tetrahedron | 12 | 6 | 6 | 6 | 0 | 0 |
| 9 | Periodic octet truss, conventional FCC cell | 12 | 0 | 24 | 9 | 3 | 15 |
| 10, 11 | Opposite Kagome distortions | 6 | 0 | 6 | 4 | 2 | 2 |

## Compatibility and stress

A bar runs from $p_i$ to $p_j+t$, where $t$ is an integer combination of
lattice vectors. Write $e=p_j+t-p_i$ and let $M$ be the diagonal metric.
Its compatibility row measures $e^T M (u_j-u_i)$, the differential of
half the squared length. This choice avoids square roots. Stress coordinates
are axial force densities (force divided by bar length). At pinned coordinates
the supports supply reactions. The two verifiers independently remove pinned
columns and reduce both $C$ and $C^T$ over the rationals.

Each free column generates a vector with a unit entry there and zero in the
other free columns. This proves independence. Substitution in the original
matrix checks every residual. The two rank counts prove completeness and
give $N_0-N_s=dV-n_{\rm pin}-E$.

## The Guest motion

The chart $(x,y)\mapsto (x,\sqrt{3}y)$ has $M=\mathrm{diag}(1,3)$.
All six Kagome bars in cells 5 and 6 have squared length four. Take
$c^2+3s^2=1$, sites $(0,0),(2c,2s),(c-3s,c+s)$ and periods
$(4c,0),(2c,2c)$. The regular cell uses $(c,s)=(1,0)$ and the twisted
cell uses $(11/13,4/13)$. At the regular point each pair of corresponding
internal and external bars supports a straight filament stress. The twist
destroys all three such pairs. Two independent extended stresses survive,
so the dimension drops by one.

Differentiation along $(\dot c,\dot s)=(-3s,c)$ gives site velocities $u$
and isotropic lattice strain $\alpha=-3s/c$. Both implementations check

$$
C u + \alpha b=0,\qquad b_{ij}=e^T M t.
$$

The regular point has $\alpha=0$ and an internal motion at fixed periods.
The twisted cell needs $\alpha=-12/11$ for this motion. Its only
fixed-period zero modes are translations. The matrix $[C\ b]$ has rank
four in both cells. See [Sun et al. on boundary conditions in twisted
Kagome lattices](https://arxiv.org/abs/1112.1109).

## Two-dimensional polarization

Use the [Kane–Lubensky winding construction](https://arxiv.org/abs/1308.0554)
with a specified cell and Fourier sign. Multiply each target displacement
by $z^a w^b$ for the bar shift $(a,b)$, with $z=e^{ip}$ and $w=e^{iq}$.
The gauge factor $w$ centers the Laurent support. We use the compatibility
determinant, so taking the adjoint reverses signs and shifting the cell
convention can add integer windings. No boundary termination is assumed.

$$
\mathcal{D}=w\det C(z,w)=A+Bz+C'/z+Dw+E/w+Fz/w+Gw/z
$$

Python expands signed permutations. C splits three intercell rows by
endpoint and evaluates eight ordinary determinants. Define
$X=B+C'$, $Y=D+E$, $Z=F+G$, and $H=F-G$. Translation sum rules give
$A+X+Y+Z=0$ and $C'-B=D-E=H$. Thus

$$
\begin{aligned}
\operatorname{Re}\mathcal{D} &= X(\cos p-1)+Y(\cos q-1)+Z(\cos(p-q)-1),\\
\operatorname{Im}\mathcal{D} &= 4H\sin(p/2)\sin(q/2)\sin((p-q)/2).
\end{aligned}
$$

All four cases have $H\ne0$. In the regular cell $X=Y=Z=0$, leaving
three lines of zeros. For the other three cells the pairwise sums of
$X,Y,Z$ are nonzero. On each line where the imaginary part vanishes,
the real part therefore vanishes only at $\Gamma$.

Take the positive $p$ loop at $q=\pi$ and the positive $q$ loop at
$p=\pi$. Each image is an ellipse of the form
$m+u e^{it}+v e^{-it}$ with rational coefficients. The origin is inside
exactly when $m^2<(u+v)^2$. The orientation is the sign of $u^2-v^2$.
Python checks the real intercept signs and sine coefficient directly.
C uses the squared radii. The winding pair in this gauge is $(0,0)$ for
the twist, $(0,-1)$ for cell 10 and $(0,1)$ for cell 11. The vector in
real space is the corresponding integer combination of the two periods.

## Record layout

After `frame` and the fixture ID come $d,V,P,E,n_{\rm pin}$, the $d$
metric entries, $V$ site coordinates, $P$ period vectors, sorted pins,
and $E$ bars. A bar contains two site indices and $P$ shift coefficients.
All indices start at zero. Next come rank, $N_0,N_s,N_0-N_s$, then the
$N_0$ displacement vectors with pins omitted and $N_s$ stress vectors, each
basis in increasing free-column order.

Cells 5 and 6 append the filament count, augmented rank, strain and six
site velocity components. All Kagome cases append the seven Laurent
coefficients in the displayed order. Cells 6, 10 and 11 finish with the
two winding integers. The regular cell has no winding through its nodal lines.
