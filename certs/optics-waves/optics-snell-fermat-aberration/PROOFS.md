# Optical identities and their domains

All refractive indices are positive. Incidence angles are measured from the normal in the first quadrant. A pair $(s,c)$ denotes sine and cosine. The half-angle parameter $0\le u\le1$ gives

$$
s=\frac{2u}{1+u^2},\qquad c=\frac{1-u^2}{1+u^2}.
$$

The identity $(2u)^2+(1-u^2)^2=(1+u^2)^2$ proves unit length. The checker uses the converse $s=u(1+c)$ with the quadrant and norm constraints. These tests also cover normal and grazing incidence.

## The least-time crossing

Let $a,b>0$, $L\ge0$, $z=L-x$, $r_1=\sqrt{x^2+a^2}$ and $r_2=\sqrt{z^2+b^2}$. The endpoints are $(0,a)$ and $(L,-b)$. At $(x,0)$ the optical path and its derivatives are

$$
T=n_1r_1+n_2r_2,\qquad
T'=n_1x/r_1-n_2z/r_2,\qquad
T''=n_1a^2/r_1^3+n_2b^2/r_2^3>0.
$$

Travel time is proportional to $T$. Since $T'$ is continuous and $T'(0)\le0\le T'(L)$, a stationary crossing exists in $[0,L]$. Outside that interval the two sides of Snell's equation have opposite signs. On the interval they are nonnegative, so

$$
T'=0 \iff n_1^2x^2(z^2+b^2)=n_2^2z^2(x^2+a^2)
\iff n_1\sin\theta_1=n_2\sin\theta_2.
$$

Squaring alone can introduce false roots outside this interval. The certificates include both positive Pythagorean lengths and check the signed residual as well.

There is a direct global argument. For $r(x)=\sqrt{x^2+a^2}$ and any displacement $t$,

$$
r(x)^2r(x+t)^2-[x(x+t)+a^2]^2=a^2t^2.
$$

If $t\ne0$, then $r(x+t)>r(x)+xt/r(x)$. Apply the same inequality to the other leg with displacement $-t$. Multiply by the indices and add. At stationarity the linear terms cancel, so $T(x+t)>T(x)$ for **every** nonzero displacement. This proves a unique minimum among single crossings.

## Transmission, polarization and rounding

Snell gives $s_t^2=(n_1s/n_2)^2$. The sign of

$$
n_2^2c_t^2=(n_2-n_1s)(n_2+n_1s)
$$

is the sign of the first factor. For $n_1>n_2$, equality at $s=n_2/n_1$ gives grazing transmission. Above it $c_t^2<0$, excluding a real transmitted direction. For $n_1\le n_2$, $s_t^2\le s^2\le1$.

For a lossless nonmagnetic dielectric interface set $N=n_1^2+n_2^2$. At $\tan\theta_B=n_2/n_1$ the unique positive incident and transmitted pairs are

$$
(s_i,c_i)=\frac{(n_2,n_1)}{\sqrt N},\qquad
(s_t,c_t)=\frac{(n_1,n_2)}{\sqrt N}.
$$

The transmitted sine follows from Snell and the cosine from unit length. Thus $\theta_B+\theta_t=\pi/2$ and the outgoing directions $(s_i,c_i)$ and $(s_t,-c_t)$ have dot product zero. Cancelling the common radical gives

$$
r_p=\frac{n_2c_i-n_1c_t}{n_2c_i+n_1c_t}=0,\qquad
r_s=\frac{n_1c_i-n_2c_t}{n_1c_i+n_2c_t}=\frac{n_1^2-n_2^2}{N}.
$$

Index contrast is essential for $r_s\ne0$. Both reflections vanish at a matched interface. Squared components and positive signs encode irrational directions exactly.

### One binary32 failure

Take $u=52/55$, $s=5720/5729$, $n_1=4456$, $n_2=4449$. Then $4449\cdot5729-4456\cdot5720=1$ and

$$
c_t^2=\frac{50976641}{649654507399041}>0.
$$

With round-to-nearest, ties-to-even, round the index ratio and sine to binary32, square each with rounding, then round their product. The result is `0x3f800001`, or $1+2^{-23}$. The square root of the resulting $-2^{-23}$ returns NaN. The Python check rounds exact fractions on the two relevant binary grids. C evaluates the operations and calls `sqrtf`. Rounding the exact final sine squared only once would give a different result.

## Ray transfer and étendue

A column is $(y,\theta)^\mathsf{T}$ in a local forward frame. Mirrors unfold the axis after reflection. Distances, focal lengths and radii are signed. Elements act in encounter order by left multiplication.

$$
P(d)=\begin{pmatrix}1&d\\0&1\end{pmatrix},\quad
L(f)=\begin{pmatrix}1&0\\-1/f&1\end{pmatrix},\quad
K(r)=\begin{pmatrix}1&0\\-2/r&1\end{pmatrix},\quad
R(i,j,r)=\begin{pmatrix}1&0\\(i-j)/(jr)&i/j\end{pmatrix}.
$$

Each determinant is 1 except at a refracting surface, where it is $i/j$. Adjacent index factors cancel. For $M=\left(\begin{smallmatrix}A&B\\C&D\end{smallmatrix}\right)$ this gives

$$
\det M=n_{\rm in}/n_{\rm out},\qquad
n_{\rm out}(y'_1\theta'_2-y'_2\theta'_1)
=n_{\rm in}(y_1\theta_2-y_2\theta_1).
$$

Indeed the wedge of the columns scales by the determinant. Changing coordinates to $(y,n\theta)$ gives determinant 1 even across index changes. In two dimensions this is equivalent to preserving the symplectic form.

### The compression obstruction

In the same index and with $B=0$ or $C=0$, $AD=1$. In particular a diagonal telescope with half the spatial scale doubles the angular scale. For an arbitrary matrix, take all rays in a filled rectangle of width $w>0$ and angular span $t>0$. Its image has projected spans

$$
w'=|A|w+|B|t,\qquad t'=|C|w+|D|t.
$$

Hence $w't'\ge (|AD|+|BC|)wt\ge|\det M|wt$. Both spans cannot decrease in air. The same bound holds for a filled axis-aligned ellipse by scaling its axes and applying $(A^2+B^2)(C^2+D^2)-(AD-BC)^2=(AC+BD)^2$. For correlated inputs a bounding rectangle may contain empty space. The invariant applies to occupied phase-space area. Clipping rays discards flux.

For a filled incident cone of solar half-angle $\alpha$, the full three-dimensional concentration bound uses the additional geometrical-optics law of projected étendue conservation. Integrating $n^2\cos\theta\,d\Omega\,dA$ over the cone gives $\pi n^2 A\sin^2\alpha$. An output hemisphere holds at most $\pi n_{\rm out}^2 A_{\rm out}$. Therefore

$$
\frac{A_{\rm in}}{A_{\rm out}}\le
\left(\frac{n_{\rm out}}{n_{\rm in}\sin\alpha}\right)^2 .
$$

This full-angle extension requires the projected solid-angle measure beyond the one-plane paraxial calculation. See [Optical Design and Characterization of Solar Concentrators for Photovoltaics, section 2.1](https://www.lth.se/fileadmin/energi_byggnadsdesign/images/Publikationer/Bok_EBD-T-05_6_G5_Johan_N.pdf#page=26).

## Imaging and optical power

For nonzero finite $s_o,s_i,f$, the transfer $P(s_i)L(f)P(s_o)$ has
$B=s_o+s_i-s_os_i/f$ and $A=1-s_i/f$. Thus $B=0$ exactly when $1/s_o+1/s_i=1/f$. Then $A=-s_i/s_o$. Negative $s_i$ describes a virtual image.

A lens of index $n$ in air has matrix $R(n,1,R_2)P(d)R(1,n,R_1)$. A unit-height axial input exits with slope $C$. Its power is

$$
-C=(n-1)\left(\frac1{R_1}-\frac1{R_2}+\frac{(n-1)d}{nR_1R_2}\right).
$$

The thin limit is $d=0$. A nonzero power gives effective focal length $-1/C$. Zero power has no finite effective focal length.

## Two-mirror resonators

Let $M=K(R_1)P(d)K(R_2)P(d)$, $d>0$, $g_i=1-d/R_i$, $g=g_1g_2$. Multiplication gives $\det M=1$, $B=2dg_2$ and $\tau=\operatorname{tr}M=4g-2$. Thus $|\tau|\le2\iff 0\le g\le1$. The flag `stable` records this closed trace test. Inside the interval the eigenvalues are distinct conjugates of modulus 1 and the powers are bounded. At either endpoint, $M=eI+N$ with $e=\tau/2=\pm1$ and $N^2=0$. Then $M^k=e^kI+ke^{k-1}N$, allowing linear drift.

Outside the interval the discriminant $\tau^2-4=16g(g-1)$ is positive. With $t=|\tau|>2$, the polynomial $z^2-tz+1$ has signs $+,-,+$ at $0,1,t$. Its roots are the eigenvalue magnitudes, with product 1. Write $|\lambda_+|>1>|\lambda_-|$. Here $B\ne0$. A launch $(0,1)$ has height

$$
y_k=B\frac{\lambda_+^k-\lambda_-^k}{\lambda_+-\lambda_-}.
$$

This solves $y_{k+1}=\tau y_k-y_{k-1}$ with $y_0=0,y_1=B$. Induction gives $|y_{k+1}|\ge(t-1)|y_k|$ for $k\ge1$. The growing mode is absent on the contracting eigenline. For example $d=1,R_1=2/3,R_2=4/3$ gives eigenvectors $(1,-3)$ and $(1,0)$ with eigenvalues $-2$ and $-1/2$. These are linear-model predictions. A finite aperture can terminate the physical path.

## Exact reflection

Measure axial distance from the vertex toward the source. A parallel incoming direction $(-1,0)$ reflects at normal $(p,q)$ into $(p^2-q^2,2pq)/(p^2+q^2)$.

For the spherical hit $(R(1-c),h)$, $s=h/R$, $c=\sqrt{1-s^2}$, take normal $(-c,s)$. The reflected direction is $(2c^2-1,-2cs)$. The ray reaches the axis after positive distance $R/(2c)$, so

$$
x=R\left(1-\frac1{2c}\right),\qquad
\Delta x=\frac R2-x=\frac R2\left(\frac1c-1\right)>0
\quad(0<h<R).
$$

The paraxial intercept $R/2$ is the limit at zero height. The formula follows the forward extension of the once-reflected ray, ignoring clipping or a second reflection. At $c<1/2$ the intercept is negative and the extension can encounter the mirror again before reaching the axis. For arbitrary rational $R,h$ the positive distance $R-x$ is encoded by $(R-x)^2=R^4/[4(R^2-h^2)]$. This allows irrational intercepts without rounding.

For the parabola $(y^2/(4f),y)$, $f>0$, take normal $(-2f,y)$. Multiplying the reflected unit vector by the positive distance $(4f^2+y^2)/(4f)$ gives exactly $(f-y^2/(4f),-y)$. Every reflected ray passes through $(f,0)$, including the axial one.
