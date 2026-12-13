# Sintering neck growth and dimensional control

A powder compact can gain strength while its dimensions and density stay
unchanged. In the [fixed-centre example](certificates/transport.json), the
neck radius triples. The bonded cross-section grows ninefold and the
curvature stress falls from 78 to 74/9 MPa. The particles remain the same
distance apart. Which transport path feeds the neck matters just as much
as how fast it grows.

These [nine theorems and four counterexamples](PROOFS.md) cover early
neck growth, dimensional allowances and the limit imposed by gas in
closed pores. All coefficients and parts are illustrative. The exact
calculations use integers and reduced fractions throughout.

## How much time does finer powder save?

Let $a$ be the particle radius, $x$ the neck radius and $K$ a fixed
coefficient for one mechanism. The early growth law is
$(x/a)^n=Kt/a^p$. For the **same neck ratio** at the same temperature,
halving the particle radius gives the following [time ratios](certificates/growth.json).

| Mechanism | Neck exponent $n$ | Size exponent $p$ | Fraction of original time |
| --- | ---: | ---: | ---: |
| Viscous flow | 2 | 1 | 1/2 |
| Evaporation and condensation | 3 | 2 | 1/4 |
| Lattice diffusion from a grain boundary | 5 | 3 | 1/8 |
| Grain-boundary diffusion | 6 | 4 | 1/16 |
| Surface diffusion | 7 | 4 | 1/16 |

Grain-boundary and surface diffusion share the same size exponent.
Their instantaneous growth rates vary differently with neck size.
In the [worked comparison](certificates/dominance.json), surface diffusion
leads up to $x/a=1/25$, where the two rates are equal. The crossover
depends on the coefficients. A saving in neck-growth time alone gives
no guarantee of a shorter firing cycle.

## Will the part meet tolerance?

* **Metal injection moulding and binder jetting.** A 25 mm green span
  becomes 20 mm when relative density rises from 1/2 to 125/128 at
  constant solid mass and equal shrinkage in every direction. The
  [tolerance calculation](certificates/dimensions.json) bounds the density
  needed for a finished span of 20 ± 0.05 mm. The tooling allowance is
  25% of the finished length, while shrinkage is 20% of the green length.
* **Support during ceramic firing.** A [sagging bridge](certificates/warp.json)
  has the same final volume and mass as the uniformly shrinking example
  at equal starting volume. No single axial measurement recovers that
  volume by cubing. The bridge sags by 1% of its original span.
* **Closed porosity.** At 90% relative density, pores of radius 10 µm
  trap insoluble gas at 50 kPa. With surface energy 1 J/m² and zero
  external pressure, isothermal compression stops shrinkage at a radius
  of 5 µm. The [density ceiling](certificates/pores.json) is **72/73**.
  The amount of gas trapped at closure matters even if the surroundings
  are subsequently evacuated.

## Checking the calculations

At a particle radius of 100 nm, the fourth power in metres remains
normal in binary32. Forming the two seventh powers separately loses
both to underflow. Near the 8 nm equilibrium,
[binary32 rounding](certificates/binary32.json) reverses the sign of
the pressure difference and hence the predicted direction of pore motion.

The [reproduction guide](BUILD.md) covers the portable proofs and the
full C11 checks. The [native kernels](native) compare six integer outputs
per schedule with the rational results. The suite covers all ten pairs of
mechanisms over 16,387 schedules. It checks every bit on scalar, AVX2 and
AVX-512F paths, runs both sanitisers, challenges the formulae and records
with deliberate errors, and reports median CPU times over seven trials.

`OMP_NUM_THREADS=1` · `WEIGHTS=0` · [Apache-2.0 licence](LICENSE)
