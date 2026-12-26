# Hybrid additive-subtractive manufacturing: equilibrium geometry theorems and design rules

Tags in brackets (A3, C3, F10 ...) are the check names printed by `verify_hasm_equilibrium_geometry.py`.
EXACT = rational or Q(√5) arithmetic, SYMPY = symbolic identity, FLOAT = numerical witness, NEGCTL = negative control.
Nothing here has been tested on a machine. Stress values in the design tables are assumed inputs, not measurements.

## 0. Setting and assumptions

A printed part carries residual stress. Cutting away stock removes stressed material, so the part springs to a new
equilibrium and the finished surface is not where the tool cut it. We want the cut `δ*` that lands on target **after** springback.

- Linear elastic, isotropic material; small strain. Thin-shell theory in A, C, D; full 3D elasticity in B6 and C6.

- `E' = E/(1-ν²)`, `Ē = E/(1-ν)`; `H` as-built and `h` finished thickness; `d0` nominal stock; tension positive.

- `σ_s` is the stress at the freshly cut surface after relaxation.

- In C the residual stress is equibiaxial and uniform over the sphere (C10 relaxes uniformity; D4 relaxes equibiaxiality).

- Not modelled: cutting forces, heat from cutting, clamping, plasticity, creep, stress added by the cut itself.

## 1. Flat wall (section A)

**A1, layer-removal law.** For *every* through-thickness stress profile, `d(w'')/dh = 6σ_s/(E'h²)`.

**A2, exact linearity.** For the self-equilibrated parabolic profile with skin stress `σ_sk`,

    w'' = -k² δ   exactly, for all 0 < δ < H,      k² = 6σ_sk/(E'H²).

*Control A2n:* a cubic self-equilibrated profile does not obey this, so the law belongs to the parabola, not to all profiles.

**A3, single-pass pre-compensation.** With both ends held at stock `d0`, the finished surface is flat iff `δ'' + k²δ = 0`:

    δ*(x) = d0 cos(kx)/cos(kL/2).

A uniform cut misses by `k² d0 L²/8` at mid-span. If the stress is misjudged by a fraction `u`, the residual is exactly
`u·d0·(sec(k_e L/2) - 1)`, where `k_e` is the value used for the cut (A3u).

**A9, stock constraint and compressive skins.** A staircase of layer height `z` on a surface whose normal makes angle `α`
with the build axis has depth `z cos α`. For tension `δ* ≥ d0`, so `d0 ≥ z cos α` suffices. For compression (`k² → -k²`)
`δ* = d0 cosh(kx)/cosh(kL/2)` is thinnest at mid-span, so the end stock must satisfy `d0 ≥ z cos α · cosh(kL/2)`.

**A4, what measure-and-recut does.** Recut number `n` gives the partial sum of the series of `sec θ`, `θ = kL/2`.
Successive corrections shrink by a ratio tending to

    Π_strip = 4θ²/π² = (kL/π)²,

so recutting converges iff `kL < π`. Matched pair: `kL = 2` shrinks every pass, `kL = 4` grows every pass (A4b, control A4n).

**A5, obstruction.** At `kL = π` no cut profile gives a flat part with equal end stock: the boundary system is inconsistent.

**A6.** The critical surface stress is exactly **twice** the Euler buckling stress of the same wall, at every wavelength.

**A7.** Referencing to a best-fit line instead of the two ends moves the first critical mode to `kL = 2π`: 4× more stress is tolerated.

**A8.** Under-relaxed recutting has error factor `1 - ω(1-Π)`. Some `ω > 0` converges iff `Π < 1`; damping cannot rescue a supercritical part.

## 2. Closed sphere, uniform cut (section B, nonlinear in the cut depth)

Skin-stress model: springback `w(h) = Λ(H-h)/h`, `Λ = Rσ_t/Ē`. Landing on outer position `T` requires `h + Λ(H-h)/h = T`:

    h* = [ (T+Λ) + sqrt((T+Λ)² - 4ΛH) ] / 2.

- **B1.** `H = 2`, `Λ = 1/4`, `T = 7/5` mm: `h* = 5/4` lands exactly; the naive cut misses by `3/28` mm = 107.1 µm.

- **B2.** The recut loop is a Möbius map with multiplier `q = h₋/h₊` (here 8/25), checked for 12 passes.

- **B3, obstruction.** The lowest reachable position is `T_min = 2√(ΛH) - Λ`, attained at `h = √(ΛH)`. Below it no uniform cut works.
  *Control B3n:* for `T = 1`, `H = 4`, `Λ = 1` the loop cycles 4 → 1 → -2 → 4 forever.

- **B4.** With a compressive skin the naive cut lands *below* target, and removing more material cannot repair it.

- **B5.** Parabolic stress: `w = Λd(1-2d)`, `d = δ/H`, so `d*` solves `2Λd² + (H-Λ)d - (H-T) = 0`, with `Λ = Rσ_sk/Ē`.

- **B6.** Any thickness (3D Lamé), pre-cut radial stress `s` at the new surface `r = c`, inner radius `a`:
  `u(c) = -s c[(1-2ν)c³ + (1+ν)a³/2] / [E(c³-a³)]`. Removing a layer equals applying surface traction `-2σ_s/c`.
  B7 recovers the shell law as the thin limit.

## 3. Closed sphere, every harmonic: the critical number (section C)

Let `Π = σ_s R/(E h)`, `λ = l(l+1)`, `ρ = h/R`. Minimising the shell energy gives, for each degree `l`, a landed shape
`S_l η_l` for a cut of amplitude `η_l`, with `S_l = 1 - Π/Π_l` (C1) and

    1/Π_l = (1-ν²)/(λ-1-ν) · { λ[(1-ν) + (ρ/2)(λ-1-ν)] / [(1-ν²) + (ρ²/12)((λ-1)² - ν²)] - 1 }.

Hence the **single-pass law** `η_l* = T_l/(1 - Π/Π_l)`. Degree 1 is a rigid shift, a datum choice (C2).

**C3, critical number.** Thin limit, minimised over all degrees:

    Π_crit = 2 / [ (1-ν) + sqrt(2(1-ν)(2+ν)) ],     attained near l(l+1) = 3(1-ν²) Π_crit R/h.

Exact cases (C5): ν = 0 → 2/3, 3/11 → 11/14, 50/171 → 114/143, 80/249 → 498/611.

**C4.** This is not the classical buckling value `Π_b = 1/sqrt(3(1-ν²))`. The ratio is `Π_crit/Π_b = 2 tan(θ/2)`,
`tan θ = sqrt(3(1+ν)/(1-ν))`. *Control C5n:* the two are distinct numbers at ν = 0.

**C6, independent check.** Exact rational solution of the 3D elasticity problem, with no shell theory, in 16 cases
(R/h = 25 to 200, four values of ν): the threshold agrees with C3 within `0.6 h/R`. The scan covers a finite range of degrees around `l*`.

**C7, obstruction.** At `Π = Π_l` the symbol vanishes and changes sign across it: the `2l+1` shapes of that degree cannot be
produced by any cut. *Control C7n:* solving the equation there fails as singular.

**C8, recut versus one pass.** After `n` recuts the error is `P^(n+1)`, `P = Π/Π_l`. One compensated cut leaves 0.
**C9, imperfect knowledge.** With stress error `u` the residual is `-uP/(1-P)`. The gain over the naive cut is `(1-P)/u`,
so compensation helps iff `u < 1-P`.

**C10, non-uniform stress.** The operator to invert is `K - σ(x)`, `K = diag(Π_l)` in normalised units. If the largest *tensile* value
of `σ` is below `min Π_l`, then `<u,(K-σ)u> ≥ (min Π_l - max σ)|u|² > 0`, so a direct solve is well posed. Compression never
breaks this, yet it can make the recut loop diverge. Exact witness: tension 0.95 Π_crit, compression -2.85 Π_crit.
**Solve for the cut; do not iterate.**

## 4. General shells (section D; local analysis, wavelengths short compared with the radii)

- **D1.** For a ripple along direction `n`, only the curvature `k_t` *across* `n` stiffens the shell. Shear stress, `k_n` and `k_nt` drop out:
  `W = -η[(σ_tt - νσ_nn)k_t + h k² σ_nn/2] / (D k⁴ + E h k_t²)`.

- **D2.** If the Gaussian curvature is ≤ 0, some direction has `k_t = 0`, and the threshold falls to twice Euler, about `h²/L²`.
  Saddle and developable regions (blade flanks) get no protection from curvature.

- **D3.** If the Gaussian curvature is > 0, the criterion is `σ_s/(E h κ_min) < Π_crit(ν)`, set by the **smaller** principal curvature.

- **D4.** For anisotropic stress the worst direction is a principal stress axis (convexity argument; tested on 6 states × 41 directions).

## 5. Spherical t-designs: rotor, bearing and gyroscopic balance (section E)

Equal masses at points `p_i` of a spherical `t`-design integrate every polynomial of degree ≤ t exactly. Therefore:

| Strength | Consequence |
|---|---|
| t ≥ 1 | `Σ w p = 0`: static balance |
| t ≥ 2 | `Σ w p pᵀ = I₃/3`, so `I = (2/3)MR² I₃`: dynamic balance about **every** axis |
| t ≥ 2 | `ω × (Iω) = 0` for every spin: no gyroscopic wobble torque (E9) |
| t | identical features at the points put nothing into harmonics `1..t`, hence, under uniform stress, no springback there either (E8) |

| Solid | N | t | first live degree | strength there |
|---|---|---|---|---|
| tetrahedron | 4 | 2 | 3 | 5/9 |
| octahedron | 6 | 3 | 4 | 7/12 |
| cube | 8 | 3 | 4 | 7/27 |
| icosahedron | 12 | 5 | 6 | 11/25 |
| dodecahedron | 20 | 5 | 6 | 11/81 |

Strengths are proved twice: by all monomial moments (E1) and by Legendre double sums (E3).
**E4:** octahedron + cube with per-point weights 1/15 and 3/40 (mass ratio 8:9) has strength exactly 5 with 14 points.

*Controls:* one mass missing (E5a), one mass misplaced (E5b), an equatorial ring that is statically but not dynamically balanced
(E5c), and the same ring's nonzero gyroscopic torque (E9n) are all rejected.

**E6, golden-angle spiral.** With `z_i = (N-1-2i)/N`, the mean of `z²` is `1/3 - 1/(3N²)`, never 1/3 (E6s, symbolic N). So it is not
a 2-design for any N. It is a good approximation but never exact: centre-of-mass offset 2.3e-2 R at N = 12 and 1.3e-5 R at N = 1000 (E7, FLOAT).

## 6. Cusp height versus toolpath length (section F)

Ball-end cutter radius `Rc`, convex sphere radius `ρ`, cusp height `ε`, angular half-pitch `φ`.

**F1, exact scallop law.** `sin²(φ/2) = ε(2Rc-ε) / [4(ρ+Rc)(ρ+ε)]`. For a concave bore replace `ρ` by `-ρ` (needs `Rc < ρ`).
**F2.** Small cusps: `s² = 8ε/(1/Rc + κ)`, `κ` = normal curvature across the feed, convex positive.

**F3, lower bound.** A connected path of angular length `ℓ` covers area at most `2ℓ sin φ + 2π(1-cos φ)` (tube inequality).
Covering `4π` forces `ℓ ≥ π cot(φ/2)`.

**F4, F5, attainment.** For `φ = π/n`, cut the sphere through an axis, draw semicircular latitude arcs on each half, and rotate one half.
The arcs join into one smooth open path of length exactly `π cot(φ/2)`. It is connected iff `gcd(m,n) = 1` (n odd) or
`gcd(2m+1,n) = 1` (n even): the two arc families are reflections of `Z_n` whose product is a shift by `2m` or `2m+1`.

So `m = 1` or `m = 0` always works. Verified for all n ≤ 60 and all rotations. The bound is therefore **sharp**.

**F3p, Pareto frontier (length of the contact path):**

    L_min(ε) = πρ sqrt[ (2ρ+ε)(2ρ+2Rc+ε) / (ε(2Rc-ε)) ]  ≈  πρ sqrt[ 2ρ(ρ+Rc)/(Rc ε) ],

strictly decreasing while `ε(2ρ+ε) < 2ρRc`, and attained whenever `φ = π/n`. Otherwise round `n` up (cost below 0.1 % in table H4).
Quartering the cusp doubles the path. The concave form follows by `ρ → -ρ`.

**Comparison of strategies**

| Strategy | Cost relative to optimum | Check |
|---|---|---|
| Rotated-hemisphere path, `φ = π/n` | 1 | F5 |
| Single closed seam path | `sec²(φ/2)` | F3 |
| Latitude rings on a cap (links not counted) | 1, length = cap area/(2 sin φ) | F7 |
| Iso-parametric meridians, cap half-angle Θ ≤ π/2 | `Θ cot(Θ/2)`: 2 on small caps, π/2 on a hemisphere | F6 |

| Golden-angle spots visited in index order | about 1.46/φ: at least 146× at φ = 0.01 | F9 |

**Golden-angle spot coverage.** Covering density = (number of spots × cap area)/(sphere area); the ideal hexagonal value is `2π/√27 = 1.2092`.

- **F8:** in the bulk, density ranges over `[9π/(10√5), π/2]`; the worst cell is a square, `3√3/4 = 1.299×` hexagonal.

- **F10s:** the lattice bends slowly, but the bend is an even quadratic map. It shifts neither the Delaunay switch nor the hole radius at
  first order, so there is no `O(1/√i)` correction to `π/2` at point index `i`.

- **F10:** on 20001 real points the worst bulk density is 1.5715 against 1.5708, with excess below `1/i` for i ≥ 25.

- **F11:** the pole is worse. The hole between points 1, 2, 4 has density 1.8606 = 1.539× hexagonal, so it sets the spot count for a whole sphere.

### 6.1 Why F10 originally failed with 1.6166

The prediction `π/2` was right and the numerical check was wrong. It accepted every *acute* lattice triangle as an empty hole. That is valid only
in a perfectly regular lattice. In the slowly shearing spiral the acute test moves at first order (`2r(f+d₂)`, F10s) while the true Delaunay switch
does not (`4rf`), so triangles containing another point slipped through with an `O(1/√i)` excess.

The fix tests each cap for emptiness. The tolerance (0.01) and window (|z| < 0.98) were not changed. Completeness is now checked too: the empty caps
number exactly `2N-4`, Euler's count, for N = 501, 2001 and 20001. The old filter is kept as control F10n, where it gives 1.6168 and is rejected.

## 7. Engineering blueprints (table H, FLOAT evaluations of the formulas above)

**Blueprint 1: thin printed wall.** Two-point datum, parabolic stress.
1. Measure `σ_sk`; compute `Π = 6σ_sk L²/(π²E'H²)`.
2. `Π < 1`: cut `δ* = d0 cos(kx)/cos(kL/2)` once. `Π ≥ 1`: stress-relieve, thicken, shorten the span with a rib, or use a best-fit datum (limit becomes 4).

| Material | H, L (mm) | σ_sk (MPa) | d0 (mm) | Π | uniform cut misses | compensated, stress known to 10 % | peak cut | recuts to 1 µm |
|---|---|---|---|---|---|---|---|---|
| Ti-6Al-4V | 2, 40 | 200 | 0.20 | 0.380 | 93.8 µm | 13.2 µm | 0.353 mm | 6 |
| Ti-6Al-4V | 1.5, 60 | 200 | 0.20 | 1.521 | 375 µm | impossible | none | diverges |

| IN718 | 3, 60 | 400 | 0.30 | 0.445 | 165 µm | 25.5 µm | 0.601 mm | 8 |
| IN718 | 5, 60 | 400 | 0.30 | 0.160 | 59.4 µm | 6.3 µm | 0.371 mm | 3 |
| Si₃N₄ | 5, 30 | 50 | 0.10 | 0.003 | 0.4 µm | 0.04 µm | 0.100 mm | 0 |

Stress knowledge is the bottleneck: at 10 % error the compensated Ti wall is still 13 µm off. The residual scales roughly with `u`,
so 1 µm in one pass needs the stress to within about 0.7 % (1 % still leaves 1.5 µm). Otherwise plan one compensated cut plus a compensated correction.

**Blueprint 2: closed spherical shell.** Compute `P = σ_s R/(E h Π_crit)`; keep `P ≤ 0.5`; scale each harmonic of the cut by `1/(1-Π/Π_l)`.

| Material | R, h (mm) | σ_s (MPa) | Π | Π_crit | P | l* | action |
|---|---|---|---|---|---|---|---|
| Ti-6Al-4V | 100, 2 | 300 | 0.132 | 0.821 | 0.16 | 10 | compensate once: 8.4× better than naive at 10 % stress error |
| IN718 | 150, 1 | 500 | 0.375 | 0.796 | 0.47 | 18 | compensate once: 5.3× |

| Ti-6Al-4V | 250, 1 | 400 | 0.877 | 0.821 | 1.07 | 23 | **do not cut**: relieve below 374 MPa for P < 1, or to 187 MPa for P = 0.5 |
| Si₃N₄ | 10, 2 | 100 | 0.0016 | 0.784 | 0.002 | 3 | springback negligible |

**Blueprint 3: limits to remember.** Sphere `R/h` must stay below `Π_crit E/σ_s`: Ti at 500 MPa 187, IN718 at 700 MPa 227, Si₃N₄ at 100 MPa 2431.
Wall `L/h` (two-point datum) must stay below 20.5, 22.7 and 74.2 for the same cases.

**Blueprint 4: rotor or gyroscope sphere.** Put identical pockets, screws or trim masses at the 12 icosahedral directions: balanced about every axis and
silent in harmonics 1 to 5. If 14 sites suit the design better, use octahedron + cube with mass ratio 8:9 per site. Do not use a golden-angle pattern where exact balance matters.

**Blueprint 5: finishing a full sphere.** Compute `φ` from F1, take `n = ceil(π/φ)`, and run the rotated-hemisphere path.
At 1 µm cusp: ρ = 25, Rc = 3 mm needs at least 53.66 m (n = 1074 gives 53.70 m); Rc = 6 mm needs 39.92 m, 26 % less. Use the largest cutter that fits.

On non-spherical surfaces F2 favours feeding so that the most concave direction lies across the feed. Global optimality is proved here only for the sphere.

## 8. Novelty, stated honestly

No literature search was done for this package, so nothing is claimed as new to the world.

- **N0, known:** layer removal (Stoney, Treuting-Read), Lamé solution, shell energy, Euler and Zoelly buckling, t-designs of the Platonic solids
  (Delsarte-Goethals-Seidel), textbook scallop formula, tube inequality (Hotelling-Weyl), sphere-filling curves (Gerlach-von der Mosel), golden-angle lattice.

- **N1, derived here by combining known parts:** the secant law and its recut series (A3, A4); factor two against Euler (A6); Möbius recut map and `T_min` (B2, B3);
  the gain law `(1-P)/u` (C9); solvable-but-loop-divergent stress (C10); curvature rules D2, D3; the sharp cusp/length frontier in tool variables (F3p with F5).

- **Worth a literature check before any claim of N2:** the closed form of `Π_crit` and its ratio `2 tan(θ/2)` to buckling (C3, C4), and F10s.

## 9. Recursive "Why?" peel

1. *Why does the finished part miss?* The removed layer carried force; the rest must rebalance (A1, B6).

2. *Why does recutting sometimes never settle?* Each recut releases more stress; the correction is a geometric series of ratio `P` (A4, C8).

3. *Why is there a threshold at all?* Springback per unit cut reaches one. The surface then moves up as fast as it is cut down (`S_l = 0`, C7).

4. *Why does curvature help a sphere but not a saddle?* Bending a doubly curved shell must stretch it. With `K ≤ 0` some direction allows bending without stretching (D1, D2).

5. *Why does `Π_crit` depend only on ν?* Stretching energy falls and bending energy rises with wavenumber. Optimising over wavenumber removes `h/R` (C3).

6. *Bedrock:* force and moment balance, Hooke's law, and the geometry of the sphere.

| Sieve test | Applied to the obstruction "no cut works at P = 1" | Result |
|---|---|---|
| T1 bug or prototype limit? | Shell formula against exact 3D elasticity (C6); nine deliberate corruptions of the script were all caught (run separately, not part of the script); F10 itself was a T1 defect, now fixed | real, not an artefact |

| T2 survives a change of representation? | ODE, energy and 3D routes agree. The strip limit **does** depend on the datum (A7) | invariant for l ≥ 2 on the sphere; the strip constant is datum-relative |

| T3 does inverting it build something? | For P < 1 the inverse is the single-pass law; above 1 the recut loop fails but a direct solve exists away from `Π = Π_l` | wall splits into "loop fails" and "no solution" |
| T4 true certificate? | Singular linear system at `Π = Π_l`, within linear elasticity with uniform equibiaxial stress | certified **under those hypotheses only** |

**Still open (`FALSE_BEDROCK_SUSPECT`):** behaviour with plasticity or stress added by cutting; an all-degree 3D proof of C6 rather than 16 cases;
the open supercritical regime, where a direct solution exists mathematically but is ill-conditioned near each `Π_l`; frontier optimality on non-spherical surfaces.
A hybrid machine can also *add* material, which relaxes `δ ≥ 0` (relevant to B4); that is not analysed here.

## 10. Reproduce

    PYTHONDONTWRITEBYTECODE=1 python3 -I -B verify_hasm_equilibrium_geometry.py

Runs in about 7 s. SymPy 1.14.0 provides the symbolic layer. Without SymPy the script exits with code 2 and reports PARTIAL.
