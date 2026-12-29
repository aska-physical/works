# HASM equilibrium geometry: cutting a printed part to land on target

A printed part carries residual stress. Cutting away stock removes stressed material, so the part springs to a new equilibrium and the finished surface is not where the tool cut it. This suite proves, in exact arithmetic, the cut that lands on target after springback, and the stress levels where no cut can work.

Every claim is machine-checked by `verify_hasm_equilibrium_geometry.py`: 28 exact checks, 23 symbolic identities, 5 float witnesses and 12 negative controls. Nothing here has been tested on a machine, and the stress values in the design tables are assumed inputs, not measurements.

## What is proved

**Flat wall, parabolic stress.** With both ends held at stock `d0`, the finished surface is flat iff the cut is

    δ*(x) = d0 cos(kx)/cos(kL/2),   k² = 6σ_sk/(E'H²).

A uniform cut misses by `k² d0 L²/8` at mid-span. Measure-and-recut converges iff `kL < π`. At `kL = π` no cut profile works at all, and that critical stress is exactly twice the Euler buckling stress of the same wall.

**Closed sphere, uniform cut.** Landing on outer position `T` needs finished thickness

    h* = [(T+Λ) + sqrt((T+Λ)² - 4ΛH)] / 2,   Λ = Rσ_t/Ē.

Nothing below `T_min = 2√(ΛH) - Λ` is reachable by any uniform cut.

**Closed sphere, every harmonic.** Each degree `l` of the cut scales by `1/(1 - Π/Π_l)`, with `Π = σ_s R/(E h)`. The thin-shell critical number is

    Π_crit = 2 / [(1-ν) + sqrt(2(1-ν)(2+ν))].

This is not the classical buckling value; the ratio is `2 tan(θ/2)`. Exact 3D elasticity, with no shell theory, agrees within `0.6 h/R` in 16 cases.

**Imperfect stress knowledge.** If the stress is known only to a fraction `u`, the gain over the naive cut is `(1-P)/u`, with `P = Π/Π_l`. Compensation helps iff `u < 1-P`. At 10 % error a compensated titanium wall is still 13 µm off, so stress knowledge is the bottleneck.

**Curvature.** On a sphere the smaller principal curvature sets the threshold. Where Gaussian curvature is zero or negative (a saddle, a blade flank) some direction bends without stretching, and the size-free protection is lost.

**Rotor balance.** Equal masses on a spherical `t`-design with `t ≥ 2` give `I = (2/3)MR² I₃` and zero gyroscopic torque about every axis. The icosahedron (12 points) and the dodecahedron (20) are silent in harmonics 1 to 5. A golden-angle spiral is never a 2-design: its mean `z²` is `1/3 - 1/(3N²)`, not `1/3`.

**Finishing a sphere.** With ball-end cutter radius `Rc`, sphere radius `ρ` and cusp height `ε`, the shortest contact path is

    L_min = πρ sqrt[(2ρ+ε)(2ρ+2Rc+ε) / (ε(2Rc-ε))],

attained exactly when the angular half-pitch is `π/n`. At a 1 µm cusp with ρ = 25 mm, a 3 mm cutter needs at least 53.66 m of path and a 6 mm cutter 39.92 m.

## Honest limits

- Linear elasticity only. No plasticity, creep, clamping, cutting forces, heat, or stress added by the cut itself.

- No physical test has been run. All stress values are assumed.

- No literature search was done, so nothing is claimed as new. Section 8 of [THEOREMS_AND_DESIGN.md](THEOREMS_AND_DESIGN.md) separates known parts from the combinations derived here.

- The cusp/length frontier is proved for spheres only. Elsewhere the local curvature rules apply, but global optimality is open.

- The 3D check of the critical number covers 16 cases, not an all-degree proof.

## Reproduction

    PYTHONDONTWRITEBYTECODE=1 python3 -I -B verify_hasm_equilibrium_geometry.py

Runs in about 7 s. Python 3 with SymPy 1.14.0 provides the symbolic layer; without SymPy the script exits with code 2 after the exact layer and reports PARTIAL. Exit code 0 means all layers passed, 1 means a check failed. The file contains no `assert` statements, so `-O` removes no checks.

Three runs (`-I -B`, `-I -O -B`, `-I -B -W error`) produce byte-identical stdout with SHA-256 `04f405173dd5b85a6c9d7d45727cdb54110f2b67ebe5b5b25f8469e7ecdb2805`. `SHA256SUMS` seals every file in this folder; check it with `sha256sum -c SHA256SUMS`.

Full proofs, design tables and the derivation of every formula above are in [THEOREMS_AND_DESIGN.md](THEOREMS_AND_DESIGN.md).

[Apache 2.0 licence](LICENSE)
