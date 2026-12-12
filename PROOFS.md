# Process window and arithmetic bounds

## Quantities and scope

The certificates ask whether a supplied pool meets three criteria in a single track and its transverse section. Width $W$ is the full width at the surface, $D$ is the depth below it and $L$ is the length along the scan. The spot radius $\sigma$ is independent of $W$. The boiling and melting temperatures are absolute. $h_s$ is energy per volume.

Each field below is an integer, including the encoded ratio $k$. All ranges include both ends. Use this column order for the [batch format](REPRODUCE.md).

| Field | Physical value | Range of field |
| --- | --- | --- |
| p | Power $P=10p$ W | 1–50 |
| a | Absorptivity $A=a/10$ | 1–10 |
| g | $h_s=g$ GJ/m³ | 1–10 |
| alpha | Diffusivity $\alpha$ in mm²/s | 1–80 |
| u | Speed $v=100u$ mm/s | 1–30 |
| s | Radius $\sigma=10s$ µm | 1–10 |
| k | $T_b/T_m=k/10$ | 11–30 |
| h, t | Hatch spacing and layer thickness in µm | 1–200 each |
| w, d | $W,D$ in µm | 1–200 each |
| l | $L$ in µm | 1–1,000 |
| tm | $T_m$ in K | 301–3,000 |

The grid spans arithmetic tests including extreme combinations. The named examples use illustrative properties and independently supplied dimensions. No fit, measurement uncertainty or prediction of geometry enters the certificates.

## Normalised enthalpy

Write $H=\Delta H/h_s$ and $r=T_b/T_m$. With coherent units the Hann–King expression gives

$$
B=\pi H^2=\frac{A^2 P^2}{h_s^2\alpha v\sigma^3}.
$$

The certificate stores $B$ exactly and encloses $H^2$ between $B/\pi_+$ and $B/\pi_-$. Since every factor is positive, the keyhole test $H>\pi r$ is equivalent to $B/r^2>\pi^3$. Conduction is the complementary side of this test. This uses the convention in [equation 7 and the following paragraph](https://pmc.ncbi.nlm.nih.gov/articles/PMC6888224/). A different definition of spot size or threshold changes the calculation.

Changing $P,v,\sigma$ by positive factors $x,y,z$ multiplies $H^2$ by $x^2/(yz^3)$ and $H$ by $x/\sqrt{yz^3}$. [The scaling checks](certificates/properties.json) double each quantity separately and also try $(3/2,3/2,6/5)$ together. The squared factors are $4,1/2,1/8$ and $125/144$.

### Why the fixed integer comparison works

For $q=5,239$ the sums of the first 24 and 25 terms of

$$
\arctan(1/q)=\sum_{j\ge0}\frac{(-1)^j}{(2j+1)q^{2j+1}}
$$

give strict lower and upper bounds by alternation. Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ reverses the second pair of endpoints. It follows by applying the tangent addition formula twice to double the first angle twice, then subtracting the second angle. The resulting tangent is one and the angle lies between zero and $\pi/2$. The oracle proves that both bounds fall inside the same interval of width $10^{-24}$, whose endpoints are $\pi_-,\pi_+$ in [the bounds record](certificates/bounds.json).

Putting the grid values into $B/r^2$ gives $10^6 X/Y$, with $X=(ap)^2$ and $Y=g^2 k^2\alpha u s^3$ using the integer diffusivity field. Hence keyholing is equivalent to $Xc>Y$ for $c=10^6/\pi^3$. For $N=1077136747$ and $M=33398$ the rational bounds prove

$$
10^6/\pi_-^3 < N/M,\qquad
0 < (N/M - 10^6/\pi_+^3) M \cdot 250000 < 1.
$$

Thus $0<X(N-Mc)<1$ throughout the grid. If the integer $XN-YM$ is positive it is at least one, so subtracting this error leaves it positive. If it is zero or negative, subtracting the error leaves it negative. **The exact test is $XN>YM$.** The oracle classifies rows directly with the two cubed π bounds. It rejects an unresolved sign.

The native factors of $YM$ are $(gks)^2$ and $\alpha u s M$. Their maxima are 9,000,000 and 801,552,000. Both final products fit in 63 bits. Widening multiplies handle the even and odd lanes separately. An increase in the grid limits would require a fresh separation and overflow proof.

## Lack of fusion and balling

At the midpoint between two track centres the transverse distance from either is $h/2$. Substitution in the ellipse of radii $W/2,D$ gives the condition for penetration to at least $t$,

$$
S=(h/W)^2+(t/D)^2 \le 1
\quad\Longleftrightarrow\quad
(WD)^2-(hD)^2-(tW)^2\ge0.
$$

This uses identical adjacent pools as in the [geometric overlap construction](https://ntrs.nasa.gov/citations/20250007052). Exact contact passes, including for a semicircle with $W=2D$. The native sum of squares can reach 3,200,000,000, so it requires an unsigned 32-bit comparison. A signed comparison would misclassify the largest rows.

For the [Plateau–Rayleigh length criterion](https://utw10945.utweb.utexas.edu/sites/default/files/2015/2015-94-Lee.pdf#page=8), balling means $L/W>\pi$. The oracle proves $333/106<\pi<355/113$. These fractions have determinant one. If $L/W$ were strictly between them, $106L-333W$ and $355W-113L$ would both be positive integers. Multiplying the first by 113 and the second by 106 and adding would give $W\ge219$, contrary to the grid limit of 200. The exact integer test is therefore $113L\ge355W$. Equality here lies strictly above π.

## Intersection and boundaries

With all remaining fields fixed, the feasible set in $(p,h,L)$ is a product of three initial integer intervals. For a reference power coordinate $p_0$ with $B_0=\pi H_0^2$, the upper limits before clipping to the grid are

$$
\left\lfloor\sqrt{\frac{p_0^2 r^2\pi^3}{B_0}}\right\rfloor,\quad
\left\lfloor\sqrt{\frac{W^2(D^2-t^2)}{D^2}}\right\rfloor,\quad
\lfloor W\pi\rfloor .
$$

When $t\ge D$ there is no positive admissible hatch. Zero denotes an empty interval. The oracle uses integer square roots after flooring rational radicands and checks each π-dependent floor at both endpoints. [The window record](certificates/window.json) includes the joint corner and the first failing step in each direction. The energy density $P/(vht)$ uses millimetres throughout. Holding this quotient fixed leaves neither $P^2/v$ nor $S$ fixed.

## Cooling and shape

The aspect ratios are $D/W$ and $L/W$. Estimate a characteristic cooling rate over a diffusion time $D^2/\alpha$ using the temperature drop from $T_m$ to 300 K. In the tabulated units this gives $C=10^6\alpha(T_m-300)/D^2$ K/s. At fixed temperature drop and depth it grows linearly with diffusivity. At fixed thermal properties and width, doubling depth doubles $D/W$ and quarters $C$.

| Illustrative inputs | Diffusivity (mm²/s) | Melting point (K) | D/W | L/W | C (K/s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| IN718 | 3 | 1,600 | 2/5 | 11/5 | 3250000/3 |
| 316L | 4 | 1,700 | 11/30 | 12/5 | 224000000/121 |
| Ti-6Al-4V | 6 | 1,900 | 1/3 | 13/5 | 3840000 |
| AlSi10Mg | 50 | 850 | 3/10 | 14/5 | 1100000000/81 |

In this order $D/W$ falls, $L/W$ rises and the estimated rate rises. Repeating the rate comparison at a common depth of 50 µm preserves that ordering. The two diagnostic flags for shape and cooling do not restrict window membership.

## A change of decision under rounding

For $(h,W,t,D)=(140,198,99,140)$ µm the signed overlap slack is $-4$ µm⁴. The [binary32 record](certificates/binary32.json) treats each operation separately, without contraction. For a positive normal value of binary exponent $e$, scale by $2^{23-e}$, divide the integers and compare twice the remainder with the denominator. On a tie, increment only an odd significand. Rescale after accounting for any carry. The final word is **3f7fffff**, the predecessor of one. Keyhole and balling tests both pass, so changing the overlap decision changes membership.
