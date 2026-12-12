# What can reach the wafer?

Use vacuum wavelength $\lambda$, wafer-side numerical aperture $A$ and
lengths in nanometres. All frequencies are in cycles per nanometre.
The [optics certificates](../data/optics.json) use nominal parameters
as exact inputs. The conclusions are conditional on the equations below.

## Trading resolution for focus

For positive process factors $k_1,k_2$, take half-pitch $R=k_1\lambda/A$
and paraxial depth of focus $D=k_2\lambda/A^2$. Eliminate $A$ to get

$$
D=\frac{k_2}{k_1^2}\frac{R^2}{\lambda}.
$$

The first certificate proves the identity as a statement about exponents.
In the order $(R,D,A,\lambda,k_1,k_2)$, the monomials $RA/(\lambda k_1)$
and $DA^2/(\lambda k_2)$ each equal one. Taking them to powers $-2$ and
$1$ and multiplying gives exponent vector $(-2,1,0,1,2,-1)$. In particular,
the aperture cancels for every positive input. At fixed wavelength and
process factors the ratio of the depths is the square of the ratio of
the half-pitches.

| Exposure | Wavelength | Aperture | $R$ at $k_1=1/4$ | $D$ at $k_2=1/2$ |
| --- | ---: | ---: | ---: | ---: |
| Dry DUV | 193 | 0.93 | 4825/93 | 965000/8649 |
| Dry ceiling | 193 | 1 | 193/4 | 193/2 |
| Water immersion | 193 | 1.35 | 965/27 | 38600/729 |
| EUV | 13.5 | 0.33 | 225/22 | 7500/121 |
| High-NA EUV | 13.5 | 0.55 | 135/22 | 2700/121 |

For EUV the factors are $3/5$ in half-pitch and $9/25$ in focus. The
[aperture change at 13.5 nm](https://www.imec-int.com/en/articles/case-high-na-euv-unlocking-next-era-chip-manufacturing)
motivates the example. Here $k_2$ is held fixed by definition. For actual
high angles and immersion, [non-paraxial focus and the medium index](https://www.lithoguru.com/scientist/litho_tutor/Tutor44%20%28Feb%2004%29.pdf)
matter. The table is a scaling exercise, with no allowance for aberration,
resist chemistry or process variation.

## Two different frequency bounds

Take a scalar, far-field imaging system with a pupil of radius
$b=A/\lambda$. A source point shifts mask frequencies by $s$ with
$|s|\le c=\sigma b$ and $0\le\sigma\le1$. Treat different source points
as mutually incoherent. A coherent point at the origin gives $\sigma=0$.
The following argument applies to projections on any unit direction.
Choosing the direction of the frequency being bounded gives the same
bound on its norm.

* A mask frequency $f$ passes from a particular source point only if
  $u=f+s$ lies in the pupil. Thus $|f|=|u-s|\le b+c$. The
  [illumination and collection apertures](https://digicoll.lib.berkeley.edu/record/274096/files/EECS-2023-37.pdf#page=28)
  together determine this limit.
* Intensity is the product of a field with its complex conjugate.
  Each intensity frequency $g=u-v$ is a difference of two transmitted
  field frequencies. Hence $|g|\le 2b$. Summing intensities with
  non-negative source weights cannot enlarge this support.

The [checker](../proofs/optics.py) verifies six exact linear combinations
of the non-negative forms

$$
(c+s,\ c-s,\ b+u,\ b-u,\ b+v,\ b-v,\ b-c).
$$

The weights in `mask` prove $b+c\pm f\ge0$, those in `intensity` prove
$2b\pm g\ge0$, and `full_pupil` gives $2b\pm f\ge0$. For example,
$(c-s)+(b+u)=b+c+f$. Each coefficient must be non-negative and the
combined form must equal the stated bound exactly. The distinction between
mask and intensity frequencies is what permits the
[alternating phase construction](patterns.md).

## Strict cutoff and dose

For an indefinitely repeated line and space pattern of pitch $P$ the
non-constant harmonics have frequencies $m/P$, where $m$ is a non-zero
integer. If $P<1/(2b)$ then even $1/P>2b$. Equivalently,

$$
k_1 = \frac{PA}{2\lambda} < \frac14 .
$$

Every such harmonic is outside the intensity support. A $P$-periodic mask
produces a $P$-periodic intensity, since the illumination shift cancels
between every pair of orders. Only the constant term survives. The same
conclusion holds for any aerial intensity required to have period $P$.
In particular an alternating field of period $2P$ cannot produce an
intensity harmonic beyond $2b$.

Normalise a positive constant image to one. At any positive uniform dose
$d$ the maximum and minimum are both $d$. The two coefficient lists in
`forbidden_image` give the Michelson numerator $0+0d$ and denominator
$0+2d$, so contrast vanishes identically. A dark image or zero dose
likewise has no modulation, although the normalised contrast then has
a zero denominator. A spatially uniform threshold can only select the
whole constant image or none of it.

There is no single linear intensity transfer function for arbitrary
partially coherent masks. The zero above means the forbidden harmonic
has no transfer. Two explicit one-dimensional diagnostics accompany the
proof, with frequencies normalised by $b$ and $h=1/(bP)$.

* `positive_order` is the fraction of a uniform source interval
  $[-\sigma,\sigma]$ inside $[-1-h,1-h]$. A point source uses membership
  directly.
* `rectangular_mtf` is the incoherent MTF for a uniform rectangular
  pupil. The autocorrelation equals the overlap length of $[-1,1]$
  and $[h-1,h+1]$ divided by two, or $\max(0,1-h/2)$.

Both diagnostics vanish below the strict pitch limit. At equality, two
opposite pupil-edge rays can beat at $2b$, while the continuous overlap
has zero length. Support alone gives no guarantee of useful contrast.
This is a dense aerial-image limit for one exposure. Individual line
widths after thresholding, near fields and multiple patterning lie
outside the argument.

## Crossing the immersion stack

At flat parallel interfaces the tangential wavevector is conserved.
In units of the vacuum wavenumber its magnitude is $A=n\sin\theta$,
with angles measured from the normal. For the
[193 nm immersion example](https://www.lithoguru.com/scientist/litho_papers/2004_139_Exploring%20the%20Capabilities%20of%20Immersion%20Lithography%20Through%20Simulation.pdf#page=4)
use ideal lossless materials. Choose glass, water and resist indices
$39/25$, $36/25$ and $17/10$. At $A=27/20$, the three sines are $45/52$,
$15/16$ and $27/34$. Multiplying each by its index gives the same $A$.

The squared normal component is $n^2-A^2$. A positive value admits
forward propagation. Zero gives a grazing ray. A negative value requires
an evanescent wave and gives total internal reflection at an interface
with a lossless half-space. For example, lowering the resist index to
$13/10$ would require a sine of $27/26$. Air would already block the ray
at the first interface. Both the liquid and the resist must therefore
have indices above the chosen aperture for a forward-propagating
hyper-NA ray. The proof excludes absorption and tunnelling through thin
layers.
