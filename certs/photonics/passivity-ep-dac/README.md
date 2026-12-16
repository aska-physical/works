# Which quantity should a photonic circuit round?

Take a lossless two-port with reflection $55/73$ and transmission $-48i/73$. Store the two components on a signed four-bit grid and the circuit returns **50 units of power for every 49 supplied**. Round the reactive coupling that generated them and it returns 49. Both calculations use precisely the same grid.

There is a limit to what that observation buys us. Increase the normalised coupling to 16 and the admittance still gives a lossless circuit, with **112.5 times the squared error** of the closest passive scattering code. We can locate the crossover exactly.

**N0** covers the Cayley identity, the local geometry of exceptional points and the unitary factorisations. **N1** covers the specific finite comparisons, rational witnesses and paired synthetic experiments here. All quantities are normalised. No measurements of fabricated devices or claims of priority enter these results.

## Where passivity fails

Write $X$ for the matrix that exchanges the two ports. The example uses $Y=rI+ixX$ at $r=0,\ x=3/8$. Each sweep uses $x=j/256$ for $1\le j\le256$. The gain column is $\|\hat S\|_2^2$ at the example point after componentwise storage. The last two columns count direct scattering roundings with gain strictly above one.

| Storage | Power gain | Lossless | $r=1/65536$ |
|---|---:|---:|---:|
| INT4 | $50/49$ | 174 | 174 |
| INT8 | $16272/16129$ | 156 | 156 |
| FP16 | $2097629/2097152$ | 125 | 112 |
| FP4 | $5/4$ | 147 | 147 |

Storing $r,x$ and applying the exact Cayley map gives **0 failures in 2,048 cases**. For a general multi-port the Hermitian part needs a positive semidefinite guard. Entrywise INT4 storage alone takes one rank-one conductance here to determinant $-2/49$.

For $x\ge1$ the first strictly better passive INT4 scattering code appears just above $(7+\sqrt{62})/13$. At $x=16$ the two squared errors per port are $450/257$ and $4/257$. At $x=1/7$ the ordering reverses, with errors $0$ and $13/1225$. [The comparison](ANALYSIS.md#where-the-error-ordering-changes) includes the grid, the saturation rule and the distinction between large admittance and a pole.

## A small change at a defective resonance

One step $\varepsilon=2^{-b}$ away from coalescence gives the following **single-branch magnitudes**. EP2 lowers gain and loss at fixed unit coupling. EP3 uses a specified rank-one perturbation. The Hermitian pair splits linearly. The last two columns come from a separate nearest-code sweep across each of two fixed coupling thresholds.

| Bits | EP2 | EP3 | Hermitian | Strict flips per 4,097 in each sweep | Peak unbroken power |
|---:|---:|---:|---:|---:|---:|
| 4 | .347985 | .396850 | .0625 | 682 | 31 |
| 6 | .176085 | .25 | .015625 | 170 | 127 |
| 8 | .088302 | .157490 | .00390625 | 42 | 511 |
| 10 | .044183 | .099213 | .0009765625 | 10 | 2047 |
| 12 | .022096 | .0625 | .000244140625 | 2 | 8191 |

The flips get rarer as the DAC improves. How can the peak get larger? The unbroken code nearest the threshold also moves closer to the defective matrix. The time to reach the peak grows with it. At the exceptional points themselves, at fixed time $3/4$, the exact maximum output powers for unit input are **4** and **16**. [The characteristic polynomials and propagators](ANALYSIS.md#exceptional-points) distinguish the relevant perturbations.

## Equal counts, different optical paths

Both meshes synthesise each target from scratch. There are 24 seeds per size, each giving a reciprocal target $V^T V$ and its matched Haar null $V$. Each entry below is **Reck / Clements** for the 16-mode Haar panel at 8 bits. $F$ is the root mean squared Frobenius error divided by $\sqrt N$. Infidelity removes global phase and common attenuation. The count gives the number of pairs in which Clements has strictly lower infidelity.

| Experiment | $F$ | Mean infidelity | Count |
|---|---:|---:|---:|
| Uniform DAC | .034574 / .034335 | .001173 / .001147 | 13 |
| DAC with adjacent heater bias | .064827 / .071595 | .001963 / .001950 | 16 |
| Same shifts with random signs | .040133 / .040139 | .001570 / .001555 | 12 |
| Subtractive dither | .034518 / .033755 | .001168 / .001118 | 15 |
| Independent control errors | .034603 / .034375 | .001169 / .001154 | 13 |
| Cell loss alone | .374460 / .367034 | .029268 / .001188 | 24 |
| DAC with cell loss | .375451 / .368048 | .030385 / .002330 | 24 |

The shorter mesh picks up more Frobenius error from this particular heater pattern. It also preserves the shape of the transformation far better under cell loss, even though it transmits less power on average. With loss alone the transmitted fractions are .42533 / .40195. Counting interferometers misses both effects.

[Derivations and experimental conditions](ANALYSIS.md#unitary-meshes) give the full DAC sweep and the independent-error law. [The paired results](mesh.json) include both target families, all 4, 8 and 16 mode experiments at 4, 6, 8 and 10 bits, sample deviations and exact integer readout totals. The Haar synthesis and trigonometry use floating point. [The rational certificates](exact.json) are separate.

## Replay

From this directory on Linux with Python 3.12 or 3.14, Bash and standard shell utilities, run

```sh
bash check.sh
```

The check verifies hashes, inspects the Python syntax tree and compares both scripts' output byte for byte with the two JSON files under isolation, optimisation and warnings as errors. It caps virtual memory at 140 MiB. The scripts use the standard library and require no downloads. To inspect a fresh result, run `python3 -I -B exact.py` or `python3 -I -B mesh.py`.
