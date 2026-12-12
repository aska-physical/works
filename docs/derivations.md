# From the common normal to the load limits

## Operating pitch circles

Consider an external involute pair with module $m$, tooth counts $z_i$, reference pressure angle $\alpha$ and pitch radii $r_i=mz_i/2$. The pitch circles are externally tangent at distance $C=r_1+r_2$. The radius to the point of tangency of their common line of action with base circle $i$ is perpendicular to that line. Its length is $b_i=r_i\cos\alpha$.

The component of a flank's velocity along the normal is its angular speed times the perpendicular distance to that normal. The two centres lie on opposite sides of the normal, so conjugate contact requires $\omega_1 b_1+\omega_2 b_2=0$. In particular, for non-zero motion,

$$
\left|\frac{\omega_1}{\omega_2}\right| = \frac{b_2}{b_1} = \frac{z_2}{z_1}.
$$

At a new separation $C'=C+\Delta C$, the same tangent construction gives

$$
\cos\alpha'=\frac{b_1+b_2}{C'}=\frac{C}{C'}\cos\alpha,\qquad
R_i=\frac{b_i}{\cos\alpha'}=r_i+\frac{b_i}{b_1+b_2}\Delta C.
$$

The two coefficients of $R_1+R_2$ are $C$ and 1. Those of $R_1z_2-R_2z_1$ and $\omega_1R_1+\omega_2R_2$ vanish separately. Checking these coefficients proves the identities throughout the admissible range of $\Delta C$ for the certified pair. The construction assumes $C'>b_1+b_2$ and actual contact on usable involutes. Increasing $C'$ strictly decreases the cosine and increases the acute operating angle.

## Contact and undercut

Write $a_i=r_i+m$ for the tip radius and $t_i=\sqrt{a_i^2-b_i^2}$ for the length of its tangent from the base circle. The working span between base tangencies is $D=C'\sin\alpha'$. The path of contact has length $t_1+t_2-D$. Dividing by the unchanged base pitch $p_b=\pi m\cos\alpha$ gives the transverse contact ratio. A value above one means overlapping engagements. A value below one leaves an open interval with no pair engaged. Exactly one would give zero overlap.

For each flank the checker places the path endpoint $D-t_j$ beyond the rack-generated start $r_i\sin\alpha-m/\sin\alpha$, and the working pitch point $R_i\sin\alpha'$ strictly between that endpoint and $t_i$. It bounds each square root by adjacent multiples of $10^{-8}$ mm, checking the squared endpoints. See the [involute construction and path length](https://www.tec-science.com/mechanical-power-transmission/involute-gear/calculation-of-involute-gears/).

For addendum coefficient $k_a$ and shift $x$, the rack cuts a distance $(k_a-x)m/\sin\alpha$ along the normal from the reference pitch point. The distance to the base tangency is $r\sin\alpha$. Avoiding undercut requires

$$
z\sin^2\alpha \ge 2(k_a-x).
$$

At zero shift the first admissible integer is the ceiling of $2k_a/\sin^2\alpha$. For $k_a=1$ the equivalent shift condition is $x\ge 1-z\sin^2\alpha/2$. The ideal sharp-rack criterion can detect a small undercut that a practical rule of thumb tolerates. The [profile shift construction](https://www.tec-science.com/mechanical-power-transmission/involute-gear/profile-shift/) also explains why the base radius stays fixed.

The angle bounds come from Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$. Two applications of the tangent doubling formula followed by subtraction verify the angle and its branch. Consecutive alternating sums enclose each arctangent. The resulting bounds for $\pi$ give intervals in radians inside $(0,1)$. Sine is increasing there, so the seventh and ninth degree alternating sums at opposite endpoints bound it. Squaring outwards gives

| Pressure angle | Lower bound for sine squared | Upper bound |
| --- | ---: | ---: |
| 20° | 0.11697777 | 0.11697778 |
| 14.5° | 0.06269014 | 0.06269015 |

Even the upper bounds times 17 and 31 respectively fall below two. The lower bounds times 18 and 32 exceed two. The same calculation gives 14 teeth for $k_a=4/5$ at 20°.

## Bending and contact

Here $b$ denotes face width, $Y$ the module-based Lewis factor and $J$ the bending geometry factor. With $K=K_o K_v K_s K_H K_B$, the two bending expressions are

$$
\sigma_b=\frac{W_t}{bmY},\qquad
\sigma_F=\frac{W_t K}{bmJ}=\frac{KY}{J}\sigma_b.
$$

The example uses $b=24$ mm, $m=3$ mm, $Y=5/16$, $J=9/32$ and $K=(5/4)(9/8)(1)(6/5)(1)=27/16$. The modified stress is therefore $15/8$ of the Lewis value. See the [spur gear bending equations](https://archive.nptel.ac.in/content/storage2/courses/112106137/pdf/2_7.pdf).

For contact, $d_1=mz_1$, $u=z_2/z_1$ and $Z_E=180$ in square-root MPa. The normalisation used throughout this repository is

$$
\sigma_H^2=Z_E^2\frac{W_t}{b d_1}\frac{u+1}{u}\frac{2}{\sin(2\alpha)}.
$$

The angle term equals $1/(\sin\alpha\cos\alpha)$. A convention that instead divides by $I=\sin\alpha\cos\alpha\,u/[2(u+1)]$ gives twice this squared stress at the same $Z_E$. Coefficients must be matched to the convention. Contact service multipliers are unity here. With fixed geometry and multipliers, replacing $W_t$ by $\lambda W_t$ multiplies both bending stresses and $\sigma_H^2$ by $\lambda$. Taking the positive contact root gives the factor $\sqrt{\lambda}$ for every positive load multiplier.

## A strict false pass

Take $b=29$, $m=3$, $Y=3187671/2^{23}$, $W_t=6612$ and allowable bending stress 200. Compare the safety factor $200/(W_t/((bm)Y))$ with one. The rational checker encodes each positive normal result by rounding its scaled significand to the nearest integer, with ties going to even. A second check uses strict inequalities against the midpoints of the adjacent words, excluding a tie in this example.

| Quantity | Binary32 word in hexadecimal |
| --- | --- |
| $Y$ | `3ec28f5c` |
| $(bm)Y$ | `42043d71` |
| $\sigma_b$ | `4347ffff` |
| Safety factor | `3f800001` |

## A moving carrier

Subtract the carrier speed from each speed and write the external and internal mesh conditions in that frame.

$$
z_s(\omega_s-\omega_c)=-z_p(\omega_p-\omega_c),\qquad
z_r(\omega_r-\omega_c)=z_p(\omega_p-\omega_c).
$$

Eliminating planet spin gives Willis' ratio $(\omega_s-\omega_c)/(\omega_r-\omega_c)=-z_r/z_s$ when $\omega_r\ne\omega_c$. Locked rotation cannot witness this quotient. Coaxiality requires equal centre distances $m(z_s+z_p)/2=m(z_r-z_p)/2$.

Rotating a planet position by one $N_p$th of a turn advances the two meshes in opposite senses. The net indexing change is $(z_s+z_r)/N_p$ pitches, using positive internal tooth counts. This must be an integer. The [assembly conditions](https://drivetrainhub.com/notebooks/gears/geometry/Chapter%204%20-%20Planetary%20Gears.html) also require clearance between neighbours. Their squared separation is $m^2(z_s+z_p)^2\sin^2(\pi/N_p)$ and must exceed $m^2(z_p+2)^2$. For 25, 20 and 65 teeth at unit module, both $6075/4$ and $2025/2$ exceed 484. The three-planet layout has integral indexing. The four-planet layout misses by half a pitch.

Taking torques proportional to $(z_s,z_r,-z_s-z_r)$ makes their sum zero. Their dot product with the three shaft speeds vanishes by the two mesh equations. The stored example checks the individual shaft powers and both balances separately.
