# Dynamic mechanical analysis of viscoelastic solids and fluids

At a fixed strain amplitude, a polymer dissipates the most energy per cycle
where its **loss modulus** peaks. The **loss tangent** measures the loss
relative to the storage modulus. Its peak can occur at a lower frequency.
That distinction matters when choosing an elastomer for a vibration mount.

The [exact certificates](certificates) cover Maxwell, Kelvin–Voigt and
standard linear solid (Zener) responses, generalised Maxwell spectra and
dynamic compliance. Ten [theorems](PROOFS.md) explain the bounds and equality
cases. Two counterexamples show how a signed branch or limited precision can
mislead a calculation. All material data are illustrative.

## Two peaks in one specimen

Consider a standard linear solid with rubbery modulus 1 MPa, glassy modulus
4 MPa and relaxation time 1/4 s. Its Maxwell branch has a 3 MPa spring.
The [frequency sweep](certificates/solids.json) gives the following values
for the whole solid.

| Angular frequency (rad/s) | Storage (MPa) | Loss (MPa) | Loss tangent |
| ---: | ---: | ---: | ---: |
| 0 | 1 | 0 | 0 |
| 2 | 8/5 | 6/5 | **3/4** |
| 4 | 5/2 | **3/2** | 3/5 |

At 4 rad/s the Maxwell branch alone has equal storage and loss moduli of
3/2 MPa. The equilibrium spring adds 1 MPa to storage at every frequency.
It therefore changes the frequency of the largest loss tangent. At a strain
amplitude of 1%, the cycle loss at 4 rad/s is exactly $150\pi$ J/m³.

A Maxwell element alone loses all rigidity in the static limit. A
Kelvin–Voigt element has constant storage and unbounded loss, so its
dynamic modulus cannot approach a finite glassy plateau.

## Checking a relaxation spectrum

* With positive relaxation times and non-negative weights, [Prony
  storage](certificates/spectra.json) increases strictly with frequency
  whenever at least one weight is positive. Cycle work is non-negative.
  The tables retain its exact coefficient of $\pi$.
* A [negative branch](certificates/signed.json) can leave storage positive
  while giving a loss modulus of **−91/101 MPa**. This fit supplies energy
  to the imposed motion and violates passivity.
* Recovering compliance requires both components of the modulus. Where
  damping is present, the in-phase product $J'G'$ falls below one.
  The missing part is precisely $J''G''$.

The [binary32 example](certificates/binary32.json) spans a factor of
100,000 in modulus. Adding the weaker branch leaves the rounded loss
unchanged. The computed sum $J'G'+J''G''$ is **16777215/16777216**.
Exact arithmetic gives one.

## Reproducing the checks

Follow the [build instructions](PROOFS.md#running-the-checks) to verify the
tables, reproduce their digests or calculate a new response. The proof
calculations use integers and rational fractions throughout.

The [native checks](native/README.md) compare eight scaled integers per
case with an independent rational calculation. The scalar, AVX2 and
AVX-512F paths cover 21,387 cases, including three temperatures, exact
peaks and values near the arithmetic limits. The suite checks every
output bit, runs both sanitisers, tests deliberately altered formulae and
reports seven-trial median CPU times. The full run requires both vector
instruction sets. The proofs run independently of them.

`OMP_NUM_THREADS=1` · `WEIGHTS=0` · [Apache-2.0 licence](LICENSE)
