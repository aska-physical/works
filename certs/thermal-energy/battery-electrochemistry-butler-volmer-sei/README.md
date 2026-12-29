# Exact battery cell certificates

A charge controller has to distinguish a positive anode potential from zero.
Rounding either side of that boundary to the same value can change a decision.
This repository checks the sign with integer arithmetic and supplies rational
witnesses for the underlying electrochemistry.

**Worked example.** At half charge and 298 K, one [synthetic cell](data/coupled.jsonl)
has an equilibrium potential of 120 mV against Li/Li⁺, an anode resistance of
2 mΩ, an exchange current of 10 A and a thermal voltage of 25.7 mV.
With symmetric Butler–Volmer kinetics,
the anode potential is positive at 29,588 mA and negative at 29,589 mA.
Two rational bounds on a logarithm suffice to distinguish those currents.

The data are illustrative. A failed voltage test flags the
[risk of lithium plating](PROOFS.md#strict-charge-ceiling). It cannot establish that dendrites have formed. The thermal test
compares ohmic heat with steady cooling. [Chemical thermal runaway](PROOFS.md#steady-thermal-ceiling)
requires additional physics. These certificates do not establish operating limits
for a manufactured cell.

## What the checks cover

The [proofs](PROOFS.md) state the hypotheses for 15 theorems. An integer
polynomial checker verifies the algebra behind each result. The independent
rational checks cover 1,718 table rows and eight
[counterexamples](data/counterexamples.json).

| Certificates | Rows | What is checked |
| --- | ---: | --- |
| [Symmetric polarisation](data/polarisation.jsonl) | 412 | Oddness, increasing current, linear and Tafel errors, passivation and dissipation |
| [Charge and discharge](data/rectification.jsonl) | 105 | Unequal polarisation at matched current for asymmetric transfer coefficients |
| [Anode potential](data/plating.jsonl) | 96 | Strict current ceiling with fixed or affine charge-transfer loss, including empty ranges |
| [Coupled charge limit](data/coupled.jsonl) | 12 | Adjacent current settings on opposite sides of the non-linear boundary |
| [Interphase growth](data/growth.jsonl) | 76 | Parabolic thickness and convex capacity retention in elapsed time |
| [Electrode balance](data/balance.jsonl) | 45 | Negative-to-positive capacity ratio and surplus charge on the first cycle |
| [Ohmic cell](data/ohmic.jsonl) | 972 | Round-trip efficiency, maximum load power and steady heat balance |

Two distinctions matter when interpreting the results. If the positive
electrode releases 3,000 mAh into 2,900 mAh of available negative capacity,
100 mAh must go elsewhere. Plating is forced only when it is the sole
remaining sink. At maximum load power, half the source power reaches the
load. With unit Coulombic efficiency the corresponding round trip returns
one third of the input energy.

## Counting charge

[The rounding witness](drift.py) adds 1,800 microampere-seconds to a 1 Ah
cell 100,000 times. Starting at a state of charge of $15/32$, integer
accumulation ends at $83/160$. Rounding each addition to binary32 gives
$1086895/2097152$, a drift of $-5013/10485760$ of full capacity.
The spacing between representable values doubles at step 61,681.
The verifier checks that transition with exact midpoint inequalities.

## Reproducing the results

Follow the [build instructions](CHECKS.md) to run the `check` target offline.
It regenerates all nine data files in memory, compares them and the
[checksum manifest](SHA256SUMS) byte for byte, then checks the mathematics
in three isolated modes.

The [C11 kernels](native/README.md) evaluate 16,387 operating points with
scalar, AVX2 and AVX-512F arithmetic. The check requires both instruction
sets. Each path must match all seven 32-bit outputs per point, including
the decision bits. The suite also checks memory safety, detects deliberate
formula changes and reports median CPU time over seven single-threaded trials.

[Apache License 2.0](LICENSE) · `WEIGHTS=0`
