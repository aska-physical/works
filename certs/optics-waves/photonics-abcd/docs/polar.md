# Polarization certificates

We take the Stokes components in the order intensity, horizontal excess,
diagonal excess and circular excess. The corresponding matrices are
$\sigma=(I,Z,X,Y)$, with $Y_{01}=-i$ and $Y_{10}=i$. For a Stokes vector
$s$ the polarization density matrix is $\rho(s)=\sum_a s_a\sigma_a/2$.
Its eigenvalues are $(s_0\pm\|\mathbf s\|)/2$, so positive semidefiniteness
is equivalent to membership in the forward Stokes cone.

## Two ways to check a Jones train

Elements occur in the order light meets them. For the product
$J=J_k\cdots J_1$, Python computes the four Pauli expansions

$$
M_{ab}=\tfrac12\operatorname{tr}(\sigma_a J\sigma_b J^\dagger).
$$

Both verifiers form the Hermitian matrix

$$
H=\tfrac14\sum_{a,b} M_{ab}\,\sigma_a\otimes\overline{\sigma_b}.
$$

C builds it in blocks and checks
$2H=\operatorname{vec}(J)\operatorname{vec}(J)^\dagger$ using row-major
vectorization. The equivalence follows from orthogonality of the Pauli
basis under the trace pairing. With output indices $u,x$ and input indices
$v,y$, pairing the map's action on $|v\rangle\langle y|$ with the matrix
entry $(u,x)$ gives $2H_{uv,xy}=J_{uv}\overline{J_{xy}}$.

The examples cover horizontal, vertical and both diagonal polarizers,
quarter-wave and half-wave plates, a rotation, identity and cascades.
We require $M_{00}>0$ for the normalized purity test. A completely dark
Jones train has rank zero and undefined normalized purity.

## Proof for all Stokes inputs

Python eliminates Hermitian Schur complements with rational pivots.
For a zero pivot, every remaining entry of its column must vanish.
Otherwise a two-by-two principal minor is negative. We set the unused
multipliers to zero. C reconstructs every entry of $LDL^\dagger$ using the
supplied unit lower triangular $L$ and nonnegative diagonal $D$. Since $L$
is invertible, the number of positive weights gives the rank.

Reshape each column of $L$ into a two-by-two matrix $K_j$ in row order.
The Jones identity then gives the full transformation

$$
\rho(Ms)=\sum_j 2D_j K_j\rho(s)K_j^\dagger.
$$

Every term is positive semidefinite on the forward cone. This proves
preservation for all inputs without any square roots. Both implementations
also apply the forward-cone test directly to the six polarized axis states.
The criterion here is realizability as a positive mixture of Jones maps.
A passive-power constraint would be an additional test.

Since $\operatorname{tr}H=M_{00}$ and
$4\operatorname{tr}(H^2)=\|M\|_F^2$, rank one saturates
$\|M\|_F^2=4M_{00}^2$ and ranks two through four give strict inequality.
Thus $P_\Delta^2=(\|M\|_F^2/M_{00}^2-1)/3$ equals one for a nonzero Jones
train. The depolarizer examples include a rank-three boundary case, a
complete depolarizer and a mixed train with complex coherency.

## Counterexamples to the axis and norm tests

Every rejection record passes the axis tests and the upper bound on the
Frobenius norm. Both verifiers check $Hv=\lambda v$ and the strict sign
$v^\dagger Hv<0$, which excludes the zero vector.

* For $M=\operatorname{diag}(1,t,t,-t)$, the spatial action contracts and
  reverses one coordinate for $0\le t\le1$. It preserves the entire cone.
  On $v=(0,1,-1,0)$, the eigenvalue is $(1-3t)/4$. The corpus accepts
  $t=1/3$ at rank three and certifies a negative eigenvalue
  $-3/40000000$ at $t=1/3+10^{-7}$. It also covers $t=3/4$ and $t=1$.
* Interchanging the last two Stokes components gives eigenvalue $-1/2$
  on $(0,1,-i,0)$.
* The map $s\mapsto(s_0,3s_1/4+s_2,0,0)$ sends
  $(1,3/5,4/5,0)$ to $(1,5/4,0,0)$ outside the cone. Its coherency has
  eigenvalue $-1/16$ on $(1,-2,0,0)$.

## Record fields

Matrices use row order. Each complex entry occupies two consecutive
rational fields, real part first.

| Tag | Payload after tag |
| --- | --- |
| `JONES` | Count from 1 through 27, that many complex two-by-two matrices, then the same fields as `POLAR` |
| `POLAR` | 16 real entries of $M$, rank, four real pivots, six complex entries of the strict lower triangle of $L$ |
| `REJECT` | 16 real entries of $M$, real eigenvalue, four complex entries of its eigenvector |

`JONES` requires rank one, while `POLAR` requires rank two through four.
A successful `REJECT` check certifies the counterexample.
