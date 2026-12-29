# Exact sintering certificates

The results below are conditional on the stated geometry, transport
path and conservation laws. The early two-particle calculation, the
whole-part mass balance and the late closed-pore calculation describe
different stages. Each can be used independently.

The [polynomial checks](identities.py) compare integer coefficients in
37 identities after clearing positive denominators. The sign arguments
below supply the domain restrictions. The [verifier](verify.py) also
substitutes each published rational witness into the original equations.
The finite examples illustrate the results. The algebra gives their range
of validity.

## Early growth

Use equal particles of reference radius $a>0$, a circular neck of radius
$x$, and $y=x/a$. The algebra uses $0<y<1$. The physical approximation
is for small isolated necks, well before impingement. The tables use
micrometres, seconds and coefficients in $\mathrm{\mu m}^p/\mathrm{s}$.
Each positive $K$ is constant for the chosen path and temperature.

The [two-sphere derivation by Engelke, chapter 2, tables 2.2 and 2.3](https://duepublico2.uni-due.de/servlets/MCRFileNodeServlet/duepublico_derivate_00078619/Diss_Engelke.pdf#page=27)
gives the geometric approximations and the exponent choices. Here $n$
denotes the neck exponent and $p$ the particle-size exponent. The source
of lattice transport in the fifth-power law is a grain boundary.

### Theorem 1. Time to a prescribed neck ratio

Assume the single-mechanism Frenkel–Kuczynski law $y^n=Kt/a^p$,
with $(n,p)$ equal to $(2,1)$ for viscous flow, $(3,2)$ for vapour
transport, $(5,3)$ for lattice diffusion, $(6,4)$ for grain-boundary
diffusion or $(7,4)$ for surface diffusion. The unique time from zero
neck radius to the target is

$$
t(y)=\frac{a^p y^n}{K}.
$$

Indeed the time equation is linear with positive slope. For $0<y<z$,
the increase in time has the sign of

$$
z^n-y^n=(z-y)\sum_{j=0}^{n-1}z^j y^{n-1-j}>0.
$$

The time is rational for rational inputs even when the inverse problem
would involve an irrational root. The [growth records](certificates/growth.json)
check $x_i=a_i y$ and both time equations for each target.

### Theorem 2. Herring scaling

Keep $K$ and the target $y$ fixed. Set $a_2=\lambda a_1$ with
$0<\lambda<1$. Substitution gives

$$
K t_2=(\lambda a_1)^p y^n=\lambda^p Kt_1,
\qquad \frac{t_2}{t_1}=\lambda^p,
\qquad \frac{t_1}{t_2}=\lambda^{-p}>1.
$$

The same cancellation applies to a common interval of neck ratios by
replacing $y^n$ with $z^n-y^n$. For $\lambda=1/2$ the time saving is a
factor of 16 for either fourth-power size law and 8 for lattice diffusion.
The tables also check $\lambda=2/3$ and $7/8$. A change of mechanism,
temperature or coefficient invalidates the cancellation in general.

### Theorem 3. Rate crossover and the leading mechanism

At a common geometry, differentiation gives the instantaneous rate

$$
v_i=\frac{dy}{dt}=\frac{K_i}{n_i a^{p_i}y^{n_i-1}}
=\frac{c_i}{y^{n_i-1}},
\qquad c_i=\frac{K_i}{n_i a^{p_i}}.
$$

Take $n_h>n_l$, $d=n_h-n_l$ and $B=c_h/c_l$. Then
$v_h/v_l=B/y^d$. The higher exponent leads precisely when $y^d<B$.
Equality is a tie. The power is strictly increasing by Theorem 1, so
there can be only one crossover. There is one in the open interval
$(0,1)$ exactly when $0<B<1$. Comparing powers avoids extracting
$d$th roots. A crossing outside the physical small-neck range need
not occur during the stage being modelled.

For the [ten pairwise comparisons](certificates/dominance.json), take
$a=10$ and $c_{\mathrm{viscous}}=1/10000$ per second. In increasing
order of exponent, choose each next coefficient as its predecessor
times the desired crossing ratio raised to their exponent difference.
The adjacent ties occur at $4/25,3/25,2/25,1/25$, respectively.
By transitivity of the adjacent comparisons the leading mechanism
therefore changes as follows.

| Range of $y$ in this example | Greatest instantaneous rate |
| --- | --- |
| $0<y<1/25$ | Surface diffusion |
| $1/25<y<2/25$ | Grain-boundary diffusion |
| $2/25<y<3/25$ | Lattice diffusion |
| $3/25<y<4/25$ | Evaporation and condensation |
| $4/25<y$ within the approximation | Viscous flow |

Each boundary has two joint leaders. The table is a constructed example
of rate comparison. A prediction for a powder requires its own measured
coefficients. Comparing total times from zero would omit the factor
$n_l/n_h$ in $B$ and answer a different question.

## Transport from the free surface

### Theorem 4. Obstruction to densification at fixed centres

Assume that all material deposited at the neck comes from exposed
particle surfaces, either by surface diffusion or by evaporation and
recondensation within the cell. There is no loss of solid, removal of
material from the contact plane, relative motion of the lattices or
rearrangement of the packing. These are kinematic assumptions of the
isolated path. The growth exponent alone cannot specify centre motion.

In the small-neck geometry with dihedral angle $\pi$, the cumulative
volume delivered to the neck is $D(x)=\pi x^4/(2a)$. This is the added
material, only part of the geometrical volume of the neck region. For
$0<x_1<x_2$, the transfer $D(x_2)-D(x_1)$ is strictly positive. Subtract
it from the surface reservoir. The sum of that reservoir and the
deposited material is always the initial solid volume $8\pi a^3/3$.
The reference radius in the curvature approximation stays fixed.

The centre pitch is $L=2a=L_0$. Any fixed-shape cell with bulk volume
proportional to $L^3$ therefore retains its volume, and

$$
\frac{L_0-L}{L_0}=0,\qquad
\rho=\frac{V_{\mathrm{solid}}}{V_{\mathrm{bulk}}}=\rho_0 .
$$

In the [two paths](certificates/transport.json), the illustrative cell
has volume $5\pi L^3/8$ and relative density $8/15$. Volume and area
fields omit a common factor of $\pi$. At fixed allowable traction the
load carried by a circular bond scales with $\pi x^2$, hence a ninefold
increase from $y=1/20$ to $3/20$. Actual failure loads also depend on
defects, contact orientation and the surrounding network.

### Theorem 5. Reduction in curvature stress

With no centre approach the meridional radius is $b=x^2/(2a)$. Take
surface energy $\gamma>0$. The magnitude of the curvature contribution
to normal stress at the edge of the grain boundary is

$$
S(y)=\gamma(1/b-1/x)=\frac{\gamma(2-y)}{a y^2}.
$$

For $0<y<z<1$,

$$
\frac{a y^2 z^2}{\gamma}[S(y)-S(z)]
=(z-y)[2y+z(2-y)]>0.
$$

Thus transport from a free surface spends part of the available
capillary driving force without densifying the cell. For $a=10$ µm and
$\gamma=1$ J/m², the drop is $628/9$ MPa. Other mechanisms can operate
concurrently and may still move the centres. This inequality alone
does not quantify their flux.

## Dimensional control

### Theorem 6. Isotropic shrinkage and the tooling factor

Use the mass of retained solid, excluding any temporary binder. Use the
same fully dense material density and temperature reference for both
measurements. Let $0<\rho_0\le\rho\le1$ denote relative densities,
$L_0>0$ a green dimension and $L>0$ its final value. Under uniform
isotropic contraction the volume ratio is $(L/L_0)^3$. Conserving
solid mass is equivalent to

$$
\rho L^3=\rho_0 L_0^3
\iff \frac{\rho}{\rho_0}=\left(\frac{L_0}{L}\right)^3
\iff \frac{L_0-L}{L_0}=1-\sqrt[3]{\frac{\rho_0}{\rho}}.
$$

The positive cube is injective. When the reduced ratio is $(p/q)^3$,
the linear scale is exactly $p/q$ and the tooling factor is $q/p$.
The implementation finds the integer roots of the numerator and
denominator separately and rejects an irrational result.

### Theorem 7. Dimensional tolerance from density

For target $T$ and tolerance $0\le e<T$, put $M=\rho_0 L_0^3$.
The dimension falls in the closed band $[T-e,T+e]$ exactly when

$$
\max\left(\rho_0,\frac{M}{(T+e)^3}\right)
\le\rho\le
\min\left(1,\frac{M}{(T-e)^3}\right).
$$

Cube the positive endpoints, substitute $L^3=M/\rho$ and multiply
by positive denominators. The larger length sets the lower density.
An inverted interval means no feasible density. The test itself needs
no cube root. The [examples](certificates/dimensions.json) include a
25 mm span with a 20 ± 0.05 mm specification and a 48 mm span that
finishes at 42 mm. The latter just meets 42.05 ± 0.05 mm and falls
short of 42.10 ± 0.05 mm.

### Counterexample 1. Sag and directional shrinkage

A bridge supported at its ends can sag under gravity while friction
restrains in-plane contraction. To isolate the geometric error, map
points of a unit bridge by

$$
(X,Y,Z)\longmapsto
\left(\frac89 X,\frac9{10}Y,\frac{16}{25}Z-\frac{X(1-X)}{25}\right).
$$

This kinematic example prescribes a displacement field. A load or
friction law would be needed to predict it for a real part. The
[bottom surface](certificates/warp.json) stays at zero elevation at
the supports and drops by $1/100$ at midspan. The triangular Jacobian
has determinant $(8/9)(9/10)(16/25)=64/125=(4/5)^3$ everywhere.
The three projected axial ratios have cubes $512/729$, $729/1000$
and $4096/15625$, all different from $64/125$. The density still
rises from $1/2$ to $125/128$ by mass conservation. Cubing a single
axial ratio would give the wrong volume.

## Isolated gas

### Theorem 8. Unique stable pore balance

Consider a spherical pore of radius $r_0>0$ containing insoluble ideal
gas at absolute pressure $P_0>0$. Fix the gas inventory, temperature and
surface energy $\gamma>0$. Set the external pressure to zero after
closure. For a quasi-static capillary response define the inward
pressure margin

$$
F(r)=\frac{2\gamma}{r}-P_0\left(\frac{r_0}{r}\right)^3 .
$$

The Laplace term and isothermal gas pressure balance exactly when

$$
r_{\mathrm{eq}}^2=\frac{P_0 r_0^3}{2\gamma},
\qquad
r^3 F(r)=2\gamma(r-r_{\mathrm{eq}})(r+r_{\mathrm{eq}}).
$$

There is exactly one positive root. Above it the pore shrinks, below
it gas pressure drives expansion. Hence stability follows for motion
opposing the sign of $F$ with positive mobility. Initially the pore
shrinks only if $P_0 r_0<2\gamma$. Equal and larger initial pressures
give stationarity and expansion respectively. The [four cases](certificates/pores.json)
include all three regimes and use exact rational square roots. Lengths
in µm and pressures in MPa give $\gamma$ in J/m².

### Theorem 9. Strict upper bound on relative density

Suppose identical isolated pores account for all void volume, solid
volume stays constant and the closure density is $0<d<1$. In units
of the initial bulk volume, the solid occupies $d$ and the voids
occupy $(1-d)(r/r_0)^3$. At balance

$$
\rho_*=\frac{d}{d+(1-d)(r_{\mathrm{eq}}/r_0)^3}<1.
$$

The denominator exceeds the numerator by a strictly positive term.
A monotone approach to balance therefore gives the upper bound
$\max(d,\rho_*)<1$, including a pore that expands from closure.
For $P_0=1/20$ MPa, $r_0=10$ µm and $\gamma=1$ J/m² the equilibrium
radius is 5 µm. Starting at $d=9/10$ leaves one eighth of the original
pore volume, giving $\rho_*=72/73$.

This is the static Laplace balance associated with a closed-pore
MacKenzie–Shuttleworth description. It does not give a time to equilibrium.
A finite external pressure $P_e\ge0$ adds $P_e r^3$ to the left of
$2\gamma r^2=P_0r_0^3$. The new left side still increases from zero,
so the root stays positive. Preventing entrapment under vacuum before
closure or allowing gas to dissolve and diffuse away changes the inventory.
Evacuating the surroundings alone cannot remove sealed gas. See
[Kang on isolated gas and densification, sections 2 and 5.1](https://www.mdpi.com/1996-1944/13/16/3578).

## Binary32 counterexamples

The [rounding traces](certificates/binary32.json) use metres and pascals.
Each input and operation rounds to nearest with ties to even. For a
seventh power, form the square, then the cube as square times base,
the fourth power as square times square and the seventh as cube times
fourth. The [encoder](binary32.py) rounds a rational significand to
an integer. The verifier instead decodes neighbouring words and
checks their exact midpoints. Subnormals have spacing $2^{-149}$.
At overflow the virtual successor of the largest finite value is
$2^{128}$. No host floating-point operations enter the proof.

### Counterexample 2. Separate seventh powers

With $a=10^{-7}$ m and $x=10^{-8}$ m, the exact ratio power is
$10^{-7}$. The fourth power $a^4=10^{-28}$ exceeds the least normal
value $2^{-126}$. Its computed word is `0x10fd87b5`. Separate seventh
powers $10^{-49}$ and $10^{-56}$ both round to zero, leaving zero
divided by zero. Raising the reciprocal radius to the seventh power
overflows. Forming the ratio first gives the finite word `0x33d6bf97`,
two representable steps above the nearest word to the exact answer,
`0x33d6bf95`.

### Counterexample 3. Direct ratio underflow

Keep $a=10^{-7}$ m and put $x=a/2^{22}$. Even with the ratio formed
first, $y^7=2^{-154}$ lies below the halfway value $2^{-150}$ and
rounds to zero. This tests the numerical range. Such a small neck
lies outside the continuum interpretation of a powder contact.

### Counterexample 4. Reversal of the pressure margin

Take $r_0=100$ nm, $r=8$ nm, $\gamma=1$ J/m² and $P_0=128000$ Pa.
The two pressures are exactly 250,000,000 Pa. Rounding the radii in
metres and forming the ratio before cubing gives gas pressure
250,000,064 Pa against capillary pressure 250,000,000 Pa.

Lower $P_0$ by $1/64$ Pa. The exact inward margin becomes
$(100/8)^3/64=15625/512$ Pa, strictly positive. The rounded gas
pressure is now 250,000,032 Pa, so the computed margin is **−32 Pa**.
An exact integer comparison after clearing denominators preserves
the correct direction even arbitrarily close to balance.
