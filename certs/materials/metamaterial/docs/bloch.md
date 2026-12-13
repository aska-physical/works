# Periodic transfer and transmission

## Two model classes

For a chain with harmonic motion, let $λ=ω^2$ and define the incoming
force variable $f_j=k_{j-1}(u_j-u_{j-1})$. Balance of forces and the
outgoing spring law give $f_{j+1}=f_j-m_jλu_j$ and
$u_{j+1}=u_j+f_{j+1}/k_j$. For the state $(u_j,f_j)^T$ the cell matrix is
$T=A_2 A_1$, where

$$
A_j=\begin{pmatrix}1-m_jλ/k_j & 1/k_j \\ -m_jλ & 1\end{pmatrix},
\qquad
Δ=\operatorname{tr}T=2-(m_1+m_2)(1/k_1+1/k_2)λ+
\frac{m_1m_2}{k_1k_2}λ^2.
$$

For a discrete Schrödinger layer use the scalar difference equation
$-u_{j+1}+(2+V_j)u_j-u_{j-1}=λu_j$. The state is $(u_j,u_{j-1})^T$.
One period has $p$ sites and $T=B_p\cdots B_1$ with

$$
B_j=\begin{pmatrix}2+V_j-λ&-1\\1&0\end{pmatrix}.
$$

This is a discrete model for a periodic waveguide or resonator array.
It makes no continuum approximation claim for arbitrary optical stacks.
The spectral parameter can have either sign in this model.

Python multiplies polynomials by convolution. C propagates the coefficients
of both basis states directly. Both evaluate all coefficients of $ad-bc$ for
$T=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$ and require
the constant polynomial one. A sampled determinant alone would only
constrain the matrix at the chosen frequencies.

## Spectrum and gap endpoints

The Floquet multiplier solves $z^2-Δz+1=0$. With $D=Δ^2-4$, the sign
of $D$ determines the following possibilities, as in
[periodic Jacobi theory](https://www.uab.edu/cas/mathematics/images/Documents/Weikard-Jacobi_matrices.pdf#page=21).

| Sign | Multipliers | Interpretation |
|---|---|---|
| −1 | conjugate unit pair | Strict passband, $Δ=2\cos(ka)$ |
| 0 | repeated $+1$ or $-1$ | Edge or band touching |
| +1 | real reciprocal pair off the unit circle | No propagating bulk state in this channel |

An edge need not open a gap. Write $A=m_1m_2/(k_1k_2)>0$. A gap record
proves $Δ(λ)+2=A(λ-l)(λ-h)$ coefficient by coefficient in Python.
C verifies both values and the sum of the roots, so an incorrect double
root fails too. For $l<h$, every $λ$ in $(l,h)$ has $Δ<-2$. The width
in squared frequency is $h-l$. The outer edges are $0,l+h$. Equal
endpoints describe a closed gap.

For equal springs, $l=2k/\max(m_1,m_2)$ and $h=2k/\min(m_1,m_2)$.
For equal masses, $l=2\min(k_1,k_2)/m$ and $h=2\max(k_1,k_2)/m$,
so the squared-frequency width is $2|k_1-k_2|/m$. General rational
inputs can give irrational endpoints. The endpoint format covers rational
roots, while point witnesses still work in the irrational case.

## Power, growth and a choice of leads

Let $u_0=0$, $u_1=1$ and $u_{n+1}=Δu_n-u_{n-1}$. Then
$u_N=U_{N-1}(Δ/2)$. Cayley–Hamilton gives $P=T^N=u_N T-u_{N-1}I$.
Python computes $P$ by repeated squaring and C by successive products.
Both compare all four entries with the recurrence, verify $\det P=1$
and check

$$
(\operatorname{tr}P)^2-D u_N^2=4,\qquad
\|P\|_F^2=2+E u_N^2,\qquad E=\|T\|_F^2-2.
$$

The second equality follows by expanding the squared norm and using
$u_N^2-Δu_N u_{N-1}+u_{N-1}^2=1$. Here
$E=(a-d)^2+(b+c)^2\ge0$, with equality only for a rotation.

- For $D<0$ the trace identity gives the uniform upper bound $2+4E/(-D)$.
- For $D=0$ the exact norm squared is $2+EN^2$. This includes $T=\pm I$.
- For $D>0$ take $s=|Δ|>2$. Removing the alternating sign when needed
  gives $|u_{n+1}|=s|u_n|-|u_{n-1}|\ge (s-1)|u_n|$ by induction.
  Thus $E>0$ and $2+E(s-1)^{2(N-1)}$ is an exponential lower bound.

Transmission requires a boundary convention. In the chosen dimensionless
state variables, attach identical unit-impedance ports with right and left
vectors $(1,i)^T$ and $(1,-i)^T$. In this basis the lower diagonal entry of
$P$ is $(P_{11}+P_{22}+i(P_{21}-P_{12}))/2$. For left incidence and no
incoming wave on the right, unimodularity gives a transmitted amplitude
equal to its reciprocal. The transmitted power fraction is therefore

$$
\mathcal T_N = \frac{4}{(P_{11}+P_{22})^2+(P_{21}-P_{12})^2}
              = \frac{4}{2+\|P\|_F^2}.
$$

The gap bound certifies exponential suppression for these ports. Changing
the state normalization or the port impedance changes the transmission.
The absence of a bulk propagating state does not force zero transmission
through a finite sample.

## Internal gap example

With $(m_1,m_2,k_1,k_2)=(1,3,1,1)$ the gap is $(2/3,2)$. At $λ=1$,

$$
T=\begin{pmatrix}-1&-1\\-1&-2\end{pmatrix},\qquad
T^{40}=\begin{pmatrix}
14472334024676221&23416728348467685\\
23416728348467685&37889062373143906
\end{pmatrix}.
$$

The determinant is exactly one. The two products in the determinant
differ by one at a scale of $10^{32}$. The isolated binary64 demo
repeats the same 40 left multiplications and obtains zero by cancellation.
This example loses precision well before exponent overflow.

## Record layout

- `chain m1 m2 k1 k2 lambda N` takes positive masses and springs and $λ≥0$.
- `gap m1 m2 k1 k2 l h` takes $0<l≤h$.
- `layers p V1 V2 V3 V4 lambda N` takes $1≤p≤4$ and zero unused potentials.

Each record first gives the four row-major polynomial entries, each padded
to $p+1$ coefficients in ascending powers, the verified determinant 1,
then $p+1$ coefficients of $Δ$. The chain and gap use $p=2$.
The gap suffix is $h-l$, $Δ((h+l)/2)$ and $h+l$.
The other suffixes contain $Δ(λ),D,\operatorname{sgn}D$, the four entries
of $P$ in row-major order, $u_N,u_{N-1}$, norm squared, the appropriate
bound or edge equality, and $\mathcal T_N$. The power range is $1≤N≤64$,
subject to checked arithmetic.

## Sweep

For the two masses 1 and 2 and unit springs the grid uses $λ=i/4096$
for $0≤i<16384$. With $S=4096^2$, each line gives the index, four entries
of $ST$ in row-major order, $SΔ$, $S^2 D$ and the sign of $D$. The C
kernel multiplies two scaled site matrices in four parallel integer lanes.
Final entries are below $22S$ in magnitude. The largest intermediate
product $-2λ(1-λ)S$ has magnitude below $24S$. The trace is bounded by $10S$. Products for the determinant
and discriminant are widened to 64 bits. The Python reference uses rational
closed forms for each entry before scaling. The pointwise comparison covers
every output byte, including all four edge cases.
