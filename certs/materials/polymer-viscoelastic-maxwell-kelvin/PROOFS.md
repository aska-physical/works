# Exact certificates and their scope

The calculation assumes small, sinusoidal shear in the linear regime at
fixed temperature. Write $S=G'$ and $L=G''$ with $G^*=S+iL$, angular
frequency $\omega\ge0$ and reduced frequency $x=\omega\tau$. Relaxation
times, viscosities and individual spring moduli are positive unless stated
otherwise. The static values are continuous extensions.

[The polynomial checker](proofs.py) expands both sides of 22 identities
as integer coefficient maps and rejects any non-zero residual. Each of
the ten results below uses these identities together with the stated sign,
limit or integration argument. The finite tables supply exact examples.
[The verifier](verify.py) checks the examples independently of the
[generator](generate.py), including the physical equations, equality
cases, choice of inputs and the canonical form of every fraction.

## Single elements

### Maxwell law

For a spring $G$ in series with a dashpot of viscosity $\eta$, put
$\tau=\eta/G$. The equation $\sigma+\tau\dot\sigma=G\tau\dot\gamma$
gives $(1+ix)G^*=ixG$. The real equations are $S-xL=0$ and
$L+xS=Gx$. Their determinant $d=1+x^2$ is strictly positive. Substitution
gives the unique solution

$$
S=\frac{Gx^2}{d},\qquad L=\frac{Gx}{d}.
$$

### Loss maximum and crossover

Clearing the same denominator gives

$$
d(G-2L)=G(x-1)^2,\qquad d(S-L)=Gx(x-1).
$$

Thus $L\le G/2$ with equality only at $x=1$. This is the unique
positive-frequency crossover and $S=L=G/2$ there. At zero both vanish.

### Fluid limit

The residuals $d(Gx^2-S)=Gx^4$ and $d(Gx-L)=Gx^3$ are non-negative.
Both upper bounds tend to zero as $x$ decreases to zero. In particular
$G'(0)=0$. Equivalently, at held strain the Maxwell stress satisfies
$\tau\dot\sigma=-\sigma$ and decays to zero. There is no equilibrium spring.

### Kelvin–Voigt obstruction

Parallel addition of stresses gives $\sigma=G\gamma+\eta\dot\gamma$,
hence $S=G$ and $L=\eta\omega$. Given any proposed bound $B\ge0$, set
$\omega=(B+G)/\eta+t$ for any further frequency increment $t\ge0$.
Then $L-B=G+\eta t>0$. Even the magnitude $|G^*|\ge L$ grows without
bound, ruling out a finite high-frequency plateau for the complex modulus.

## Standard linear solid

### Rubbery and glassy bounds

Put a spring $A=G_\infty>0$ in parallel with a Maxwell branch of modulus
$C=G_1>0$. Write $B=G_0=A+C$. The equations for the branch apply to
$S-A$ and $L$, giving

$$
S=A+\frac{Cx^2}{d},\quad L=\frac{Cx}{d},\quad
d(S-A)=Cx^2,\quad d(B-S)=C.
$$

Thus $A\le S\le B$. The lower bound holds with equality at zero. The
upper bound is approached only in the limit $x\to\infty$.

### Loss-tangent maximum

Let $r=\sqrt{A/B}$ and $h=Br=\sqrt{AB}$. Since $C>0$, $0<r<1$.
The in-phase modulus is positive, so the following factorisation fixes
both the bound and the equality case.

$$
dS=B(r^2+x^2),\qquad d(CS-2hL)=CB(x-r)^2.
$$

Consequently $\tan\delta=L/S\le C/(2\sqrt{AB})$ with equality precisely
at $\omega=r/\tau$. The loss modulus itself still peaks at $1/\tau$.
For point evaluations [the oracle](laws.py) checks that both parts of
the reduced fraction $A/B$ are perfect squares before taking their
integer roots. Irrational peak locations raise an error. The identity
itself holds for all positive $A,C$.

## Finite Prony spectra

### Strict storage increase

Let $A\ge0$ and take any finite number of branches with $G_k\ge0$,
$\tau_k>0$ and at least one positive weight. Parallel addition gives

$$
S=A+\sum_k\frac{G_k x_k^2}{1+x_k^2},\qquad
L=\sum_k\frac{G_k x_k}{1+x_k^2},\qquad x_k=\omega\tau_k.
$$

For two angular frequencies $w$ and $w+y$ with $w\ge0$ and $y>0$,
put $d_k(w)=1+(\tau_k w)^2$. Each storage increment satisfies

$$
d_k(w)d_k(w+y)\big[S_k(w+y)-S_k(w)\big]
=G_k\tau_k^2 y(2w+y).
$$

The right side is strictly positive for every active branch. Summing
proves strict increase, including for intervals starting at zero.

### Work per cycle

Set $\theta=\omega t$, $\gamma=\gamma_0\sin\theta$ and
$\sigma=\gamma_0(S\sin\theta+L\cos\theta)$. In $\oint\sigma\,d\gamma$
the mixed sine and cosine term integrates to zero and the integral of
$\cos^2\theta$ over a period is $\pi$. Hence

$$
0\le W_{\rm diss}/\pi=\gamma_0^2 L
\le \frac{\gamma_0^2}{2}\sum_k G_k.
$$

For an existing loss $l/b$ with $b>0$, adding a branch $Gx/d$ changes
the numerator of work divided by $\pi$ on denominator $bd$ by exactly
$\gamma_0^2 bGx\ge0$. Start with zero loss. The upper bound follows
by applying the Maxwell peak bound term by term. Work is strictly positive
at positive frequency and non-zero amplitude, and zero at the static
limit. This checks the cyclic isothermal dissipation consequence of the
Clausius–Duhem inequality. The tables store the rational coefficient
of $\pi$ without approximating the constant.

## Dynamic reciprocity

### Complex inverse

Use the convention $J^*=J'-iJ''$. For $N=S^2+L^2>0$,

$$
J'=S/N,\qquad J''=L/N,\qquad
SJ'+LJ''=1,\quad LJ'-SJ''=0.
$$

These are the two components of $G^*J^*=1$. The static fluid has
$S=L=0$ and the table deliberately omits its undefined inverse.

### Phase and in-phase product

Where $S>0$ the imaginary identity gives $J''/J'=L/S=\tan\delta$.
The real identity gives

$$
J'S=\frac{1}{1+\tan^2\delta},\qquad 1-J'S=\frac{L^2}{N}.
$$

The product is strictly below one for non-zero damping. At zero damping
and positive storage it equals one.

## Two counterexamples

**Negative cycle work.** The [signed example](certificates/signed.json)
uses an equilibrium modulus of 2 MPa and pairs of modulus and relaxation
time $(1,1)$ and $(-2,1/10)$ in MPa and seconds. At 10 rad/s the storage
is $201/101$ MPa, while the loss is $10/101-1=-91/101$ MPa.
With $\gamma_0=1/100$, the cycle work is $-91\pi/1010000$ MPa.
This particular spectrum violates passivity. The sign of a single
weight alone does not determine the sign of the sum.

**Absorption in binary32.** The [rounding example](certificates/binary32.json)
takes $A=1$, branches $(100000,1)$ and $(1,1/512)$ and
$\omega=3/512$. All inputs are exactly representable. Round after each
operation to nearest, with ties going to the even significand. The weaker
branch contributes $3/262144$, less than half the spacing $1/16384$ at
the stronger branch's rounded loss $4799835/8192$. Their rounded sum
therefore equals the stronger term alone. Rounding the exact sum once
gives $9599671/16384$, one spacing higher. The rounded compliance dot
product is $1-2^{-24}$.

[The rounding code](binary32.py) uses rational spacing and integer
remainders to generate the example. The verifier searches ordered finite
bit patterns for the two neighbours of each exact result. It also checks
ties across exponent and subnormal boundaries. No hardware floating-point
operation enters either calculation.

## Running the checks

The portable checks use Python 3.10 or newer with its standard library,
GNU Make and a SHA-256 checksum utility. The [native build](native/README.md)
adds a C11 compiler with the required vector intrinsics and sanitisers.
No network access or package installation is needed during verification.

```sh
make proofs mutations
OMP_NUM_THREADS=1 make check
make clean
```

The full target runs both scripts with `-I -B`, `-I -O -B` and
`-I -B -W error`. Generation compares the four JSON files and
[SHA256SUMS](SHA256SUMS) byte for byte. Use `make regenerate` to replace
the artefacts intentionally after changing the [inputs](specimens.py).

[The mutation tests](tests/test_proofs.py) change each of 619 scalar
fields by one, then separately try 18 source faults. Each altered
generator must successfully produce a different, readable set of files
before the semantic verifier can reject it.

To calculate a response from the repository root, use integers or
`Fraction` for every parameter. With moduli in MPa, the work coefficient
is in MJ/m³ and the compliance components are in inverse MPa.

```python
from fractions import Fraction as Q
from laws import compliance, prony, tangent_peak, work_over_pi

omega, tangent = tangent_peak(1, 3, Q(1, 4))
storage, loss = prony(1, [(3, Q(1, 4))], omega)
print(omega, tangent, storage, loss)       # 2 3/4 8/5 6/5
print(*compliance(storage, loss))          # 2/5 3/10
print(work_over_pi(loss, Q(1, 100)))       # 3/25000
```
