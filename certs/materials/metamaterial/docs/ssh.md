# Chiral chains, boundaries and the domain wall

Use a unit cell $(A_j,B_j)$ with amplitude $v>0$ on $A_j B_j$ and
$w>0$ on $B_j A_{j+1}$. The Hamiltonian has zero diagonal. In the mechanical
interpretation, the scalar compatibility operator is
$(D a)_j=v a_j+w a_{j+1}$. The off-diagonal blocks of $H$ are $D$ and
$D^T$, and $D^T D$ is the unit-mass dynamical matrix for unit constraint
stiffness. An energy of the chiral operator is a signed singular value.

## Bulk and semi-infinite boundaries

For a mode $a_j=z^j$ the symbol is $h(z)=v+wz$. The unit circle is
traversed counterclockwise. The two real intercepts $v+w$ and $v-w$
determine whether this circle encloses the origin. The winding is one if
$w>v$ and zero if $v>w$. This gives the 1D Kane–Lubensky polarization in
cells in this convention, and the SSH Zak phase in units of $\pi$ modulo
two. Changing the cell or direction changes the winding convention.
See [Kane and Lubensky](https://arxiv.org/abs/1308.0554) and
[Asbóth, Oroszlány and Pályi, chapter 1](https://arxiv.org/abs/1509.02295).

The full gap is $2|v-w|$. At equality the winding is undefined. Indeed
$|h(e^{i(\pi+q)})|^2=(v-w)^2+2vw(1-\cos q)$, so the gap closes linearly
with squared slope $vw$ at the crossing.

The root $r=-v/w$ obeys $v+wr=0$. For $w>v$, the semi-infinite chain
starting on $A_0$ has a zero mode with $A_j=r^j$, $B_j=0$. Its squared norm
is $1/(1-r^2)$. Reflection gives the right mode on the opposite sublattice.
The recurrence and strict decay prove the infinite-tail statements without
a numerical cutoff. When $v\ge w$ this formal solution fails to decay.

## A finite open chain

For $N$ complete dimers, $\det H=(-1)^N v^{2N}\ne0$ in every phase.
The two truncated edge profiles $L,R$ leak at the opposite ends with
amplitude $\delta=v r^{N-1}$. Treating $\pm\delta$ as the exact inner
energies gives an error for $N>1$. For instance, $v=2,w=3,N=2$ gives
$\delta=-4/3$, and

$$
H(L+R)-\delta(L+R)=(0,-8/9,-8/9,0)^T.
$$

The polynomial is $(E^2-1)(E^2-16)$ and the inner energies are $\pm1$.
More generally, $\|H L\|=|\delta|$ while
$\|L\|^2=1+r^2+\cdots+r^{2N-2}>1$ for $N>1$. The smallest singular value
of $H$ is therefore strictly smaller than $|\delta|$.

The exact inner pair is $\pm E_*$, where $E_*$ is the first positive root
of $P(E^2)=\det(EI-H)$. Python builds the leading principal determinants
of $EI-H$ directly along the bonds. C builds those of $E^2 I-D^T D$,
whose Gram matrix has diagonal $v^2,v^2+w^2,\ldots$ and off-diagonal $vw$.
Both tridiagonals are irreducible. In each leading-minor sequence starting
with 1, sign changes count eigenvalues above the trial value. This follows
from the signs of successive determinant ratios in symmetric elimination.
An interior zero is flanked by opposite signs from the three-term
recurrence, so dropping zeros preserves the count. A final zero is counted
with the right-hand limit by strict interlacing. For positive trial energies
the two sequences give the same count.

An open interval must have nonroot endpoints and counts $N,N-1$. This
isolates an algebraic root even when the energy is irrational. A singleton
must have zero determinant and count $N-1$. For these rational energies
both verifiers also construct both eigenvectors and check every residual.

## Wall

Take left couplings $v_L>w_L>0$ on rows $j<0$ of $D$ and right couplings
$w_R>v_R>0$ on rows $j\ge0$. With $A_0=1$ and all $B_j=0$, the solution
for $j\ge0$ is

$$
A_{-j}=(-w_L/v_L)^j,\qquad A_j=(-v_R/w_R)^j.
$$

Both ratios have modulus below one. Their two linear identities extend
the exact zero residual to every row. The recorded window from $A_{-N}$
to $A_N$ is also a finite chain with one extra A site and a zero residual
at both free ends. The recorded norm is the infinite squared norm,
including the central amplitude once.

## Record order

- `ssh v w N lo hi` allows $1\le N\le8$ and $0<lo\le hi$. Outputs begin
  with the two intercepts, parity sign, winding (−1 marks the crossing),
  gap, $vw$, and $r$. Next come the $N+1$ coefficients of $P$ in ascending
  powers of $E^2$, followed by the determinant and sign-change count for
  each endpoint. A singleton adds the two $2N$-entry eigenvectors at
  positive and negative energy with $A_0=1$. For winding one, append the
  semi-infinite squared norm, $L$, $R$, $\delta$, and both $2N$-entry
  residuals $H(L+sR)-s\delta(L+sR)$ with $s=1,-1$. All vectors alternate
  A and B sites.
- `wall vL wL vR wR N` allows $1\le N\le12$. Outputs are the two signed
  tail ratios, squared norm, $4N+1$ amplitudes and $4N+1$ residuals.

The C arithmetic limit also applies to coefficients and evaluated
determinants. A narrow interval with large denominators can exceed it.
