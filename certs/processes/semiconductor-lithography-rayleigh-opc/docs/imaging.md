# Printing a discrete contour

Each clear mask cell contributes a translated copy of the same intensity
response. The five taps on each axis are $b=(1,4,6,4,1)$, indexed from
$-2$ to $2$. Their sum is 16. For a binary mask $M$, the aerial image is

$$
I(x,y)=\frac{1}{256}\sum_{i,j=-2}^{2} b_i b_j M(x-i,y-j).
$$

A cell prints when $D I(x,y) \ge T$ at dose $D$ and threshold $T$.
The rational blur and hard threshold define the entire process here.
Widths count printed cells. The results apply to this grid, with no
subcell interpolation or calibration to a particular resist.

## Restoring both line ends

At unit dose and $T=1/2$, the two cells at either end of a two-by-seven
bar each receive $(6+4)(6+4+1)/256=110/256$. They fall below threshold.
Adding one clear cell on each side of each end makes two hammerheads.
Each end cell gains $(4+1)6/256$, bringing it to $140/256$.

The outermost dark frame is omitted here. A hash marks a clear mask cell
or a printed image cell.

```text
Mask      Print     New mask  Print
......    ......    ......    ......
..##..    ......    .####.    ..##..
..##..    ..##..    ..##..    ..##..
..##..    ..##..    ..##..    ..##..
..##..    ..##..    ..##..    ..##..
..##..    ..##..    ..##..    ..##..
..##..    ..##..    ..##..    ..##..
..##..    ......    .####.    ..##..
......    ......    ......    ......
```

After correction the weakest target cell receives $140/256$. The largest
off-target value is $99/256$, one row inwards beside each hammerhead.
The full eight-by-eleven field includes the two-cell reach of the kernel,
so all cells outside it receive zero intensity.

## Matching isolated and dense widths

For infinite vertical lines the vertical sum cancels one factor of 16.
At unit dose and $T=23/32$, a horizontal numerator of at least 12 prints.
The intended width is three cells, centred on $x=0$.

| Mask | Centre | At $x=1$ | At $x=2$ | Printed width |
| --- | --- | --- | --- | --- |
| Three clear cells, isolated | 14/16 | 11/16 | 5/16 | 1 |
| Three clear cells, pitch four | 14/16 | 12/16 | 10/16 | 3 |
| Five clear cells, isolated | 16/16 | 15/16 | 11/16 | 3 |

The neighbouring line contributes the extra $1/16$ at the dense edge.
Widening the isolated opening by one cell on each side removes the
two-cell width difference. The gap in the dense array stays dark.

## A tie at the dose threshold

Keep the original three-cell isolated mask and set $D=2192477/2097152$.
The dose, intensities and threshold are exactly representable in binary32.
At both edges the product is

$$
D \frac{11}{16}=\frac{24117247}{33554432}
=\frac{23}{32}-2^{-25}.
$$

The spacing between adjacent binary32 values here is $2^{-24}$. The
product lies halfway between the threshold and its predecessor. The
threshold word `0x3f380000` has an even significand, so rounding to nearest
with ties to even admits both edge cells. The printed width rises from
one cell to three. [The verifier](../proofs/imaging.py) checks every
product word against the midpoints to its two neighbours using rational
arithmetic, with a separate check for zero.
