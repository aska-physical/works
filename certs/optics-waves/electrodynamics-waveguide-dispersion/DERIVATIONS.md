# What the certificates prove

The arguments below apply to a uniform, straight rectangular guide with a perfectly conducting wall. Each record checks one instance of the algebra. The arguments about all indices, the continuous boundary problem and signal propagation are given here.

## Modal power

Take peak phasors with factor $\exp(i\pi(k_z z-\omega t))$ and $\omega=\omega_{\rm phys}/\pi$. The transverse eigenvalue is $\pi^2 k_c^2$. Substitution in the homogeneous wave equation gives $\omega^2=c^2(k_z^2+k_c^2)$. Holding the guide and indices fixed gives $\omega\,d\omega=c^2 k_z\,dk_z$. Thus $v_p=\omega/k_z$ and $v_g=d\omega/dk_z$ have product $c^2$. The strict bounds follow from $0<k_z<k_0$. Both impedance ratios solve the transverse curl equations with $\mu=\eta_0/c$ and $\epsilon=1/(c\eta_0)$.

Write $\|F\|^2=\int_A |F|^2\,dA$ and $h^2=\|H_t\|^2>0$. The transverse relation $E_t=Z(H_t\times\hat z)$ gives

$$
\mathcal P_z=\frac12\int_A(E_t\times H_t^*)\cdot\hat z\,dA=\frac12 Z h^2.
$$

For propagation, $Z$ is positive real, so $P_z=\operatorname{Re}\mathcal P_z=\|E_t\|^2/(2Z)>0$. To recover the longitudinal norms, let $F_z$ denote $H_z$ for TE or $E_z$ for TM. The transverse gradient has squared norm $\pi^2 k_c^2\|F_z\|^2$ by integration by parts with Neumann or Dirichlet data. The transverse component of that same field is $i k_z\nabla_t F_z/(\pi k_c^2)$. Therefore

$$
\begin{aligned}
{\rm TE}:\quad & E_z=0,\quad k_z^2\|H_z\|^2=k_c^2 h^2,\\
{\rm TM}:\quad & H_z=0,\quad k_z^2\|E_z\|^2=k_c^2\|E_t\|^2 .
\end{aligned}
$$

Substitution of $\|E_t\|^2=Z^2h^2$ yields $\epsilon\|E\|^2=\mu\|H\|^2$. The stored energy per unit length is $U=(\epsilon\|E\|^2+\mu\|H\|^2)/4$. For TE this reduces to $\mu h^2 k_0^2/(2k_z^2)$ and for TM to $\mu h^2/2$. In either case $P_z/U=c k_z/k_0$. The [checker](checker/physics.py) verifies each half of the energy independently and compares power to $U v_g$.

### Below cutoff

When $0<k_0<k_c$, set $s=i\alpha$ with $\alpha>0$ and $\alpha^2=k_c^2-k_0^2$. The dispersion equation has no real root. The root $k_z=s$ gives the factor $\exp(-\pi\alpha z)$. Since $1/s=-s/\alpha^2$,

$$
Z_{\rm TE}=-\eta_0 k_0 s/\alpha^2,\qquad Z_{\rm TM}=\eta_0 s/k_0.
$$

Both real parts vanish. The time-averaged axial Poynting density $\operatorname{Re}(Z)|H_t|^2/2$ vanishes pointwise, and so does its integral. The checker multiplies rational pairs modulo $s^2=-\alpha^2$ and checks both components of each complex power. It never needs $\alpha$ itself.

## Signal fronts

The group velocity describes a narrow packet. A bound on the front follows directly from the source-free time-domain equation for a real mode,

$$
u_{tt}=c^2 u_{zz}-\lambda^2 u,\qquad \lambda=c\pi k_c.
$$

Put $p=u_t$, $q=c\,u_z$, $r=\lambda u$. Then $p_t=c q_z-\lambda r$, $q_t=c p_z$ and $r_t=\lambda p$. The terms in $\lambda pr$ cancel in the local conservation law

$$
e=(p^2+q^2+r^2)/2,\qquad j=-cpq,\qquad e_t+j_z=0.
$$

The [front records](data/fronts.jsonl) give two integer matrices of linear forms. The checker expands their Gram matrices to verify all coefficients of

$$
2(ce-j)=c[(p+q)^2+r^2],\qquad
2(ce+j)=c[(p-q)^2+r^2].
$$

For smooth compactly supported data, the derivative of the energy to the right of $z=z_0+ct$ is $j-ce\le0$ at the moving boundary. To the left of $z=z_1-ct$ it is $-j-ce\le0$. Initially empty exteriors stay empty because energy is nonnegative. Apply the same bound to the difference between two solutions to bound the propagation of a change in the data. A phase crest can travel faster than this front.

## Cutoff ordering and the open ellipse

For $a>b$, compare $a^2 b^2 k_c^2=m^2 b^2+n^2 a^2$. The unique minimum over nonzero pairs is $b^2$. After $(1,0)$, the candidates $(2,0)$ and $(0,1)$ give $4b^2$ and $a^2$. Every other pair dominates one of $(3,0),(0,2),(1,1)$ coordinatewise. Each of their squared values exceeds $\min(4b^2,a^2)$. This covers the infinite lattice, including the equality case $a=2b$.

[Construction](producer/spectrum.py) tests rational points in the enclosing box. [Verification](checker/spectrum.py) clears denominators to obtain integers $U,V,T>0$ with $U^2 m^2+V^2 n^2<T^2$. For each $0\le m\le\lfloor T/U\rfloor$, the last index in the closed column is

$$
n_*=\left\lfloor\operatorname{isqrt}(T^2-U^2m^2)/V\right\rfloor .
$$

An equality at $n_*$ moves that pair into the cutoff list. Remove the origin. If the remaining set is $L$, the point count is $|L|$ and the physical count is $|L|+\#\{(m,n)\in L:mn>0\}$.

## Boundary obstructions

The [rectangular waveguide boundary conditions](https://web.mit.edu/6.013_book/www/chapter13/13.4.html) impose zero longitudinal electric field and zero normal derivative of the longitudinal magnetic field on the wall.

**TM axes.** With $A=\exp(i\pi x/a)$ and $B=\exp(i\pi y/b)$, the product of the two longitudinal sines times $(2i)^2$ equals $(A^m-A^{-m})(B^n-B^{-n})$. A zero index cancels every Laurent coefficient and every derivative. For $k_c>0$ the reconstructed TM fields all vanish.

**TE₀₀.** The candidate $H_z$ is constant across the section. The wall forces zero electric circulation. Integrating Faraday's law over the section gives $0=i\omega_{\rm phys}\mu ab H_z$. At positive frequency $H_z=0$. A field left over with both longitudinal components zero would have to be TEM.

**TEM.** In a simply connected cross-section the curl-free transverse electric field has a potential. The source-free divergence condition gives $\Delta\Phi=0$. One conducting boundary fixes a single value $V_0$. For $w=\Phi-V_0$, Green's identity gives $\int_A|\nabla w|^2=0$ since both the interior Laplacian and the boundary value vanish. Thus $E_t=0$, and Faraday's law also forces $H=0$. A nontrivial TEM voltage requires distinct conductor potentials, as in a coaxial line.

The discrete version uses a unit square mesh with a fixed outer ring. For the interior incidence matrix $D$ with wall columns removed, $D^T D$ is the grounded five-point Laplacian. Its quadratic form is the sum of squared edge drops after extending $w$ by zero to the wall. A zero sum forces each value to equal the wall value along a connected path. The [producer](producer/obstructions.py) solves the integer system by fraction-free elimination. The [checker](checker/obstructions.py) builds the matrix from edges, checks all harmonic equations and edge energy, and recovers the positive leading minors through exact $LDL^T$ pivots.

## Integer replay

Each line contains 16 decimal integers in this order.

```text
K X Y delta sign modes C H vp_num vp_den vg_num vg_den te_num te_den tm_num tm_den
```

Here $K,X,Y$ are $k_0,m/a,n/b$ multiplied by the same denominator. The signed result is $K^2-X^2-Y^2$. Its sign is $-1,0,1$ for decay, cutoff and propagation respectively. The propagating multiplicity is one on an axis and two off the axes. Other rows carry zero modes and ten trailing zeros.

The export rescales speeds by the denominator of $c$ and impedances by the denominator of $\eta_0$, leaving integer references $C,H$. For a propagating row the C reader recovers the scaled $k_z$ from $K C\,v_{p,\rm den}/v_{p,\rm num}$. Its square is an integer, so a rational root must be integral. The reader checks divisibility, the root, and each ratio. This rejects exchanged phase and group speeds even if their product survives.

With $M=2^{31}-1$, inputs satisfy $1\le K\le M$, $0\le X,Y\le M$ and $X+Y>0$. Thus $2M^2<2^{63}$. The ten positive product inputs are each at most $10^4$. The velocity residual in integer units is

$$
v_{p,\rm num}v_{g,\rm num}-(C v_{p,\rm den})(C v_{g,\rm den}).
$$

The impedance residual uses $H$ in the same way. Factors fit signed 32 bits, including the intermediate products bounded by $10^8$. Each widening multiplication returns a signed 64-bit lane, with the largest denominator product bounded by $10^{16}$. The SIMD paths use four or eight lanes and finish remainders in scalar code. AVX-512F suffices. Auto-vectorisation is disabled in the scalar baseline.
