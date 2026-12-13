# Hertz contact, wear and bearing life

A ball running in a race with a radius three per cent larger than its own
has an effective radius of $103/3$ ball radii in that section. Store the two
radii in binary32, subtract the curvatures and invert the result, and the
answer lands **15 representable steps above** the correctly rounded value.
The [rounding record](certificates/binary32.json) shows why. The subtraction
itself is exact, but cancellation magnifies the effect of earlier rounding.

This collection contains **15 theorem certificates and eight counterexamples**
for rolling and sliding contacts. The calculations use integers and fractions.
They keep powers of radii, pressures and lives exact, and enclose angles
between rational bounds.

## Engineering results

| Question | Result |
| --- | --- |
| How does the contact patch change with load? | An eightfold load doubles the [circular contact radius](certificates/contact.json), quadruples the approach and doubles the peak pressure. |
| Can the same pressure factor be used for a roller? | The peak is $3/2$ times the mean in circular contact and $4/\pi$ times the mean in line contact. The [pressure integrals](docs/laws.md) give the two factors. |
| Where does shear peak beneath a ball? | At Poisson ratio $3/10$, the [unique centreline maximum](docs/shear.md) lies between $0.48086a$ and $0.48087a$ below the surface, where $a$ is the contact radius. |
| How much material is lost? | In the [sliding example](certificates/service.json), a load of 500 N over 25 mm² removes 1/400 mm³ in one metre of travel. Doubling the hardness halves the depth at fixed wear coefficient. |
| Which film ratios count as mixed lubrication? | The [film checks](docs/laws.md#film-thickness-and-speed) include $\Lambda=1$ in the mixed regime and $\Lambda=3$ in full film. They compare squared lengths throughout. |
| What is the cost of doubling the bearing load? | Basic rating life falls by a factor of eight for balls and by more than ten for rollers, since $2^{10}=1024>10^3$. |

The [centreline proof](docs/shear.md) explains how high shear beneath the
surface can contribute to spalling. Actual damage also depends on defects,
traction and loading history. Zero minimum film thickness rules out complete
fluid separation. It cannot establish that seizure will occur.

## Reproducing the checks

The [verification guide](docs/verification.md) gives the offline build steps
and a worked calculation. The full check compares the scalar, AVX2 and
AVX-512F [integer kernels](native/README.md) with an independent rational
calculation over 8,203 cases. It exercises changed equations, checks every
output bit and reports median CPU times over seven single-threaded trials.
The certificate checks also run on machines without either vector extension.

[Apache-2.0 licence](LICENSE) · `WEIGHTS=0`
