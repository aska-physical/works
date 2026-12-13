# How to obtain an 80 nm pitch

All distances are in nanometres at the wafer. These examples isolate three
different mechanisms. They share a target pitch, but each has its own
assumptions about what limits printing.

## Alternating phase

Consider coherent on-axis illumination, a perfect hard pupil and identical
rectangular openings of width 40 at pitch $P=80$. Choose a cell of length
$2P$ with openings centred at $0$ and $P$. The second opening transmits
field amplitude $s=+1$ for the binary mask and $s=-1$ for a 180° phase shift.

The Fourier coefficient at $m/(2P)$ is the product of a single-opening
coefficient and $1+s(-1)^m$. Translation by half the cell gives the parity
factor. The binary mask cancels odd orders. Alternating phase cancels even
orders, including the zero order. This is the
[two-beam mechanism described by Mack](https://www.lithoguru.com/scientist/litho_tutor/Tutor47%20%28Nov%2004%29.pdf).

With $\lambda=193$ and $\mathrm{NA}=27/20$,

$$
\frac1{160}<\frac{\mathrm{NA}}{\lambda}<\frac1{80}.
$$

Only orders $-1,0,1$ fit through the pupil. The single-opening coefficient
is positive for these orders. For $m=\pm1$ the cosine in the integral
stays positive across the centred opening and the sine integrates to zero.
The two sidebands therefore have the same real coefficient. Each mask
retains just one absolute order, so its common amplitude factor divides
out of the contrast. Intensities in the table use this normalisation
separately for each mask. Their absolute doses cannot be compared.

| Mask | Field at orders $(-1,0,1)$ | Intensity | Michelson contrast |
| --- | --- | --- | --- |
| Binary | $(0,2,0)$ | $4$ | $0$ |
| Alternating | $(2,0,2)$ | $8+8\cos(2\pi x/P)$ | $1$ |

The intensity harmonic is the difference between the two field frequencies.
Its frequency $1/P$ is twice the magnitude $1/(2P)$ of either sideband.
This doubles the limiting frequency relative to a conventional binary
grating under on-axis coherent illumination. It remains within the intensity
support $2\mathrm{NA}/\lambda$. Contrast follows from the extrema at
$x=0$ and $x=P/2$. The generator autocorrelates the field orders and the
verifier evaluates the fields at these two points independently.

## Litho–etch–litho–etch

Give each indivisible rectangle a vertex. Join two vertices exactly when
their minimum Euclidean separation is below the same-mask spacing $S$.
The rule permits equality. For axis gaps $g_x,g_y$ clipped at zero the
test is $g_x^2+g_y^2<S^2$.

A legal split into two masks assigns different masks across every edge.
Conversely, every proper two-colouring separates every conflicting pair
and so gives a legal split. This equivalence assumes only the pairwise
spacing rule, with no preassigned colours or other process constraints.

Breadth-first search colours each component by even or odd distance from
its root. Adjacent vertices differ in depth by at most one. If their
colours coincide, their depths are equal. Their tree paths back to the
first common ancestor have equal length and share no other vertex.
Adding the offending edge closes a simple odd cycle. A colour would have
to reverse an odd number of times and return unchanged. If no such edge
exists, the colouring itself certifies the split. An exhaustive check on
all 1,099 labelled simple graphs with one to five vertices tests this
construction against direct assignment.

In the regular array, eight 40 nm lines lie on 80 nm centres. Adjacent gaps
of 40 fail the 120 nm spacing rule. Second neighbours have exactly 120 nm
clearance. Alternating masks therefore work and each mask has pitch 160.

### Where a stitch helps

The two T-shaped layouts use a separate illustrative rule $S=20$. Coordinates
in the records are $[x_{\min},y_{\min},x_{\max},y_{\max}]$. In both examples
the vertical stem spans $[-18,18]$ in $x$ and ends at $y=0$.

* In the triangle, the horizontal tips are 18 apart and each is 19 above
  the stem. All three pairs conflict.
* In the pentagon, two intermediate features sit 18 above the stem and
  22 apart. Each lies 10 below the arm on its side. The arms are 18 apart.
  These five edges form a cycle with no chord.

Neither layout admits a two-mask assignment with the stem intact. Split
the stem into strips spanning $[-18,1]$ and $[-1,18]$. Their 2 nm overlap
preserves the union. The squared distances from each outer feature nearest
the stem to the opposite strip become $8^2+19^2=425$ and $10^2+18^2=424$
respectively, both above $20^2$. The resulting cycles have four and six
vertices. Each permits two assignments related by exchanging the masks.
This checks the geometry of [a stitch under a spacing rule](https://nanocad.ee.ucla.edu/wp-content/papercite-data/pdf/j36.pdf#page=7).
A process would also need width and overlay tolerances.

## Self-aligned double patterning

For a straight periodic array, take mandrel pitch $T$, width $w$ and
sidewall thickness $t$. The spacers on a mandrel $[x,x+w]$ occupy
$[x-t,x]$ and $[x+w,x+w+t]$. After mandrel removal, successive centre
distances alternate between $w+t$ and $T-w-t$. Uniform half pitch
requires $w+t=T/2$. With $T=160$ and $w=t=40$ the eight spacer intervals
match the transverse sections of the eight target lines exactly. This
[sidewall construction](https://www.cerc.utexas.edu/utda/publications/C117.pdf#page=2)
covers an interior cross-section. Ends and trim-mask design lie outside
the calculation.
