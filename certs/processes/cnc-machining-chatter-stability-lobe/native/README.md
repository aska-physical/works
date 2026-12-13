# Integer kernels

Each input is a frequency ratio, damping ratio and normalised cutting gain.
For integers `u`, `v` and `p` the scaling is

$$
r=u/128,\qquad \zeta=v/128,\qquad m K_s b/k=p/32768,
$$

where $m$ counts active cutting edges. The driver accepts
$1\le u\le224$, $0\le v\le32$ and $0\le p\le32768$.
It rejects the undamped pole $(128,0)$ before dispatch. The supplied
example has $k=16384$ N/mm, $K_s=2048$ N/mm² and two active edges.
One tick in $p$ therefore represents $1/8192$ mm of depth.

Let $a=16384-u^2$, $h=2uv$ and $D=a^2+h^2$. The receptance is

$$
G=\frac{16384}{k}\frac{a-ih}{D}.
$$

The grid contains one newline-terminated row per point, with eight
space-separated decimal integers in the following order.

| Inputs | Receptance | Sign of floor margin | Sign of branch margin |
| --- | --- | --- | --- |
| $u,v,p$ | $a,-h,D$ | $\mathrm{sgn}(4v(128+v)-p)$ | $\mathrm{sgn}(D+pa)$ |

The last five integers are independent reference outputs. A positive
sign means the tested depth is below the corresponding limit. Zero
preserves equality. When $a\ge0$, the branch margin stays positive
because there is no finite positive critical depth at that frequency.
A single branch test cannot exclude instability on other branches.
The companion speed index links damped, above-resonance rows to spindle
speed intervals by line number. The kernels receive the corresponding
frequency ratios directly.

## Bounds and checks

The magnitude of $a$ is at most 33,792 and $h$ is at most 14,336. Consequently
$1\le D\le1\,347\,420\,160$. The largest positive $a$ is 16,383,
so $-1\,107\,296\,256\le D+pa\le1\,884\,258\,304$.
The floor margin lies between −32,768 and 20,480. All products, sums
and differences fit in signed 32-bit lanes, including the scalar path.

The driver accepts 1,000 to 1,048,576 points and requires all three
signs for each margin. Each block has 16 lanes. A partial block repeats
the last sample and its expected outputs. All five words are checked
bit by bit against the reference and between implementations. The driver
requires both AVX2 and AVX-512F and fails if either is unavailable.

For each implementation the mutation suite recompiles four changes
separately. It perturbs the real denominator term, halves the damping
term and shifts each of the two strict boundaries by one integer unit.
A fault counts as detected only when the altered path reports a
positive number of differing bits.

The timing pass runs the same padded blocks repeatedly in one thread.
It rotates the order over seven trials and reports median process CPU
time using the C clock. The speed ratio divides the scalar median by
the corresponding vector median. Parsing, reference checks and phase
calculations are outside the timed loop.
