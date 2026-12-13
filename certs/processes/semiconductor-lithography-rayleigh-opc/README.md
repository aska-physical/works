# Exact certificates for optical lithography

At a wavelength of 193 nm and a numerical aperture of 1.35, can a mask
produce lines on 80 nm centres? Under coherent, on-axis illumination a
binary grating passes only the zero order. Alternating the phase of
neighbouring openings by 180° cancels that order and lets two sidebands
form the image. In the ideal pupil the contrast rises from zero to one.

The same pupil places a limit on both masks. For a dense pitch
$P < \lambda/(2\,\mathrm{NA})$ the pupil cannot transmit two waves far
enough apart in spatial frequency to form the required intensity pattern.
Increasing the dose leaves the image uniform. In the Rayleigh equation
$P/2 = k_1\lambda/\mathrm{NA}$ this rules out $k_1 < 1/4$.

## What the certificates establish

The [three datasets](data/) contain nine theorems and four counterexamples.
Each claim has a mathematical check and a reproducible set of inputs.
All proofs use integers and exact fractions.

| Engineering question | Result |
| --- | --- |
| [What does a larger aperture cost in focus?](docs/optics.md) | At 13.5 nm, raising the aperture from 0.33 to 0.55 reduces the half-pitch to 3/5 and the paraxial depth of focus to 9/25 at fixed process factors. |
| [Can a ray cross the immersion stack?](docs/optics.md#crossing-the-immersion-stack) | A ray of aperture 1.35 crosses water of index 1.44. A resist of index 1.30 would require a transmitted sine of 27/26. |
| [Can LELE separate the features?](docs/patterns.md) | Under the spacing rule a split exists exactly when the conflict graph is bipartite. Two T-junctions contain odd cycles. A 2 nm overlap stitch repairs each example. |
| [Can sidewalls halve the pitch in SADP?](docs/patterns.md#self-aligned-double-patterning) | Spacers 40 nm thick on 40 nm mandrels at 160 nm pitch give uniform 80 nm centres. |
| [Does optical proximity correction (OPC) restore the contour?](docs/imaging.md) | Four serifs recover both ends of a shortened bar. Widening an isolated opening brings its printed width into line with a dense array. |
| [Can binary32 change the critical dimension?](docs/imaging.md#a-tie-at-the-dose-threshold) | Rounding a dose product up by $2^{-25}$ admits an extra cell at each edge. The exact width is one cell and the rounded width is three. |

The optical bounds concern dense, periodic aerial images in a single
far-field exposure. The contour examples use a specified discrete blur
and threshold. Their dimensions are grid counts. A fabrication process
would also require measured optical and resist parameters.

## Reproducing the work

The [verification guide](docs/verification.md) gives the build instructions
and test coverage. The full check requires AVX2 and AVX-512F. The rational
certificates can be checked separately on other processors.

The [native C11 interface](native/FORMAT.md) accepts mask patches, pupil samples,
process limits and proposed colourings. Each scalar and vector result must
match the reference in every bit. The benchmark reports the median CPU time
over seven trials on one thread.

[Apache License 2.0](LICENSE) · `WEIGHTS=0`
