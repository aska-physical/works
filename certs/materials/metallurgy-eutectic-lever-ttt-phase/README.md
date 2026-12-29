# Exact certificates for binary alloys

How much of a casting forms as primary solid, and how much freezes at the
eutectic? For an Al–Si charge containing 7% silicon by mass, the equilibrium
calculation gives **107/219** of the charge as eutectic. A two-step calculation
with no diffusion in the solid leaves **175930/341259** of the charge as liquid
at the same temperature. The [solidification records](data/solidification.jsonl)
account for every increment of solid and every unit of solute.

The [nine algebraic proofs](theorems.py) cover the phase rule, the lever rule,
the limits of a tie line, constituent balance, enrichment, the final freezing
step, excess liquid, grain strengthening and the shear limit. The accompanying
tables give **55 exact examples and 11 counterexamples**. All calculations use
integers and rational numbers, including the tests of binary32 arithmetic.

[Run the checks](CHECKS.md) · [Read the derivations and sources](METALLURGY.md) · [Inspect the integer kernels](native/README.md)

## Phase amounts and microconstituents

At fixed pressure the Gibbs phase rule gives $F=C-P+1$. A binary system with
three phases has no intensive degree of freedom. The temperature and the
three phase compositions are fixed at the reaction. The overall charge can
still vary. The [diagram readings](data/invariants.jsonl) below are rounded
engineering inputs, taken as exact rationals for the calculations.

| Reaction | °C | Solute | Low product (%) | Parent (%) | High product (%) |
|---|---:|---|---:|---:|---:|
| Pb–Sn eutectic | 183 | Sn | 18.3 | 61.9 | 97.8 |
| Al–Si eutectic | 577 | Si | 1.65 | 12.6 | 99.83 |
| Fe–Fe₃C eutectic | 1147 | C | 2.14 | 4.30 | 6.70 |
| Fe–Fe₃C eutectoid | 727 | C | 0.022 | 0.76 | 6.70 |

For a charge $x$ on a tie line with endpoints $a<b$, the two phase fractions are

$$
f_\alpha=\frac{b-x}{b-a},\qquad f_\beta=\frac{x-a}{b-a}.
$$

The [28 partitions](data/partitions.jsonl) each satisfy $f_\alpha+f_\beta=1$
and $af_\alpha+bf_\beta=x$. Each also gives the primary fraction and the
amount of parent that reacts. Splitting that parent into its products and
adding back the primary solid recovers the same two phase fractions.

For example, at 40% Sn the primary Pb-rich fraction is $219/436$ and the
eutectic fraction is $217/436$. Both contain Pb-rich solid, so the total
Pb-rich fraction is larger, at $578/795$. In the iron–cementite system the
eutectic produces ledeburite. At the lower, eutectoid temperature, austenite
decomposes to pearlite. The [isothermal examples](data/holds.jsonl) illustrate
what specified start and finish times can tell us about that transformation.

[Six charges outside their tie lines](data/outside.jsonl) give a negative
fraction and a complementary fraction above one. The adjacent single-phase
field follows from the specified diagram section. The sign test alone rules
out the proposed pair of phases.

## Segregation and grain size

In the discrete Scheil–Gulliver calculation each new layer retains the solute
it captured on freezing. The remaining liquid becomes richer with each step.
All eight paths stop exactly at the eutectic composition. Earlier layers
contain less solute than they would at equilibrium, which accounts for the
excess liquid.

The [strength table](data/strength.jsonl) follows Hall–Petch strengthening
down to an illustrative grain diameter of 10 nm. Below that diameter a
continuous softening law represents a possible change to grain-boundary
sliding. At 2.5 nm the extrapolated strength is 6,100 MPa, above the chosen
ideal shear limit. The softening branch gives 1,600 MPa. These are
shear-equivalent stresses for an illustrative material. The crossover and
the softening law require material-specific evidence before use in design.

## When the fractions add up but the solute does not

In a [synthetic narrow corridor](data/binary32.jsonl) near a tin mass fraction
of 0.619, binary32 gives $13/16$ and $3/16$ in place of $31/38$ and $7/38$.
The fractions still sum to one. Reconstructing the composition with separate
rounded products and a rounded sum shifts it by one unit in the last place.
In the second example the distinct endpoints round to the same number and
the apparent tie line has zero width.

## Verification

The C11 scalar, AVX2 and AVX-512F paths each produce 20 integer results for
8,197 states. The checks require zero differing bits against the rational
reference and between paths. The [reproduction guide](CHECKS.md) covers
byte-for-byte regeneration, mutation testing, both sanitisers and the
seven-trial CPU-time benchmark.

[Apache-2.0 licence](LICENSE)
