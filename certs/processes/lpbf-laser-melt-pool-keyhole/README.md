# Where the melt pool leaves the process window

Three laser powder bed fusion tracks can have exactly the same volumetric energy density and fall into three different regimes.

| Power (W) | Scan speed (mm/s) | Hatch (µm) | Layer (µm) | Result |
| ---: | ---: | ---: | ---: | --- |
| 120 | 800 | 90 | 30 | Sound conduction |
| 240 | 1,600 | 90 | 30 | Keyhole threshold crossed |
| 120 | 800 | 135 | 20 | Lack of fusion |

All three deliver $500/9$ J/mm³. Doubling the power and scan speed together preserves the energy per unit length, but the square of the normalised enthalpy doubles. In the third row the hatch grows by half whilst the layer thins by a third. Their product stays fixed, yet the overlap score rises from $181/225$ to $8161/8100$, just beyond the point where adjacent pools meet.

The [certificates](certificates/window.json) hold the pool geometry fixed at 150 µm wide, 45 µm deep and 400 µm long to isolate those effects. A track 472 µm long would also fail the Plateau–Rayleigh test at that width. For the first row, allowing only power, hatch and length to vary, the last admissible combination on the grid is **140 W, 111 µm and 471 µm**. All three limits can be attained together.

## How close is close enough?

At a width of 198 µm and a depth of 140 µm, try a hatch of 140 µm and a layer of 99 µm. The exact overlap score is $192099601/192099600$. Rounding each division, square and addition to binary32 gives $16777215/16777216$. One calculation finds a gap. The other accepts the track. The [rounding record](certificates/binary32.json) gives the bits at each step.

The [derivation](PROOFS.md) shows how to decide both comparisons with π using integers, including the awkward case of a track whose length divided by its width is exactly $355/113$. An independent rational calculation supplies the expected answers for 262,143 rows. The scalar, AVX2 and AVX-512F implementations check every output bit against them.

## What the results cover

The geometry and thermal properties are inputs. The [four alloy examples](certificates/properties.json) show how aspect ratios and a cooling rate estimated from the diffusion time change with those inputs. They illustrate the arithmetic. The ranking depends on the chosen values.

Here, *sound* means that the three stated criteria admit the track. Establishing whether a printed part is free of porosity would also require measurements of the pool and evidence that the thresholds apply to the material and operating conditions.

[Reproduce the checks and timings](REPRODUCE.md) · [Licence](LICENSE)
