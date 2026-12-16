# What survives a missing feedback packet?

With half the packets missing, doubling the correction gives a mean multiplier of $-1/2$ and an energy multiplier of $5/2$. The mean trajectory converges to zero while the expected energy grows by a factor of two and a half at every step.

There is a second difficulty even if we get the energy multiplier below one. A three-state system with a second-moment radius of $53/80$ reaches **90.915 times** its initial expected energy at step seven. Whether we lose a packet and where the correction enters the equations both matter.

**N0** denotes standard identities and background. **N1** denotes the scoped derivations, exact witnesses and reproducible synthetic experiments below. The experiments use normalised parameters. They establish no field failure rates or priority claims.

## Two boundaries and a gain

Take $x_{t+1}=(F+s\xi_t K)x_t$, with independent receptions of probability $q=1-p>0$. Restoring the nominal mean takes $s=1/q$. In a common triangular basis each diagonal pair $(f,k)$ contributes

$$r(s)=p|f|^2+q|f+sk|^2,\qquad r(1/q)=|f+k|^2+\frac{p}{q}|k|^2.$$

The maximum of these contributions is the second-moment radius. If $|f+k|<1$, the unbiased ceiling and the interior minimum are

$$p_{\max}=\frac{1-|f+k|^2}{1-|f+k|^2+|k|^2},\qquad
s^*=-\frac{\operatorname{Re}(\bar f k)}{|k|^2}.$$

Take the smallest ceiling across modes. A positive interior optimum requires $\operatorname{Re}(\bar f k)<0$. It minimises expected squared amplitude, including bias. Pure packet variance alone would favour switching feedback off.

**N1.** At $p=1/2$ the two scalar systems require opposite adjustments to the unbiased gain.

| $f$ | $k$ | Unbiased mean | $p_{\max}$ | $s^*$ | $r(2)$ | $r(1)$ | $r(s^*)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | −3/2 | −1/2 | 1/4 | 2/3 | 5/2 | 5/8 | 1/2 |
| 5/4 | −1/2 | 3/4 | 7/11 | 5/2 | 13/16 | 17/16 | 25/32 |

For $(1,-2),(1,-1)$ the shared minimax gain is $2/3$ and the radius is $5/9$. Change the second pair to $(9/10,-2/5)$ and the optimum becomes $(41+\sqrt{769})/96$. [The proof and exact comparisons](ANALYSIS.md) include the Lyapunov interpretation, ties and boundary optima.

## Which way does the coupling run?

**N1.** Adding a strictly upper triangular shear in a shared triangular basis changes the asymptotic radius by exactly zero. Close the return path with

$$F=\begin{pmatrix}1/2&1\\0&1/2\end{pmatrix},\qquad
K=\begin{pmatrix}0&0\\3/8&-1/2\end{pmatrix}$$

and the unbiased ceiling falls from the diagonal prediction of $4/5$ to **$11/16$**. At $p=3/4$ the mean still decays and $\det(I-M_2)=-99/1024$.

For the compatible blocks $F=(3/4)I+2N$, $K=-I$, $N_{i,i+1}=1$, start at the last coordinate vector and take $p=3/8$. The peaks are global over integer time in this coordinate norm.

| States | Gain | Radius | Peak step | Peak expected squared norm |
|---:|---:|---:|---:|---:|
| 2 | 8/5 | 53/80 | 3 | 3354317/512000 |
| 2 | 3/4 | 27/128 | 1 | 539/128 |
| 3 | 8/5 | 53/80 | 7 | 1906633997665597/20971520000000 |
| 3 | 3/4 | 27/128 | 3 | 39138147/2097152 |

A separate centred shear gives a cubic times a decaying exponential. It peaks at $1501268337/16777216$ on step six. The ordinary three-state block has a quartic term as well.

## Three physical calculations

### PMU feedback on the IEEE networks

**N1.** After Kron reduction to two machines, a phasor measurement unit supplies a wide-area speed and angle combination. Each row averages the normalised mechanical energy over steps 1 through 24, 20 weight assignments and 160 paired packet histories at $p=1/2$. Each triplet is **unbiased / fixed / optimal**. The null preserves degrees, connectivity and the branch weight multiset.

| Topology | FP16 | INT8 | INT4 |
|---|---|---|---|
| 14 | 2.48673 / .03500 / .03104 | 1.35019 / .03517 / .03106 | 1.59790 / .04021 / .03254 |
| 14 rewired | 4.02111 / .03647 / .03154 | 1.33703 / .03663 / .03156 | 1.59323 / .04181 / .03300 |
| 30 | 1.50827 / .03387 / .03227 | 1.30773 / .03397 / .03229 | 1.56141 / .03771 / .03400 |
| 30 rewired | 2.09195 / .03449 / .03165 | 1.33311 / .03462 / .03168 | 1.58884 / .03884 / .03318 |
| 57 | 1.98327 / .03405 / .03109 | 1.36073 / .03419 / .03111 | 1.66289 / .03863 / .03250 |
| 57 rewired | 6.07708 / .03729 / .03178 | 1.33317 / .03748 / .03180 | 1.54534 / .04254 / .03312 |

All 60 original and 60 rewired **linear** systems fail mean-square decay at that rate under unbiased compensation. All pass with either alternative. Quantisation changes the feedback law. The rewired 57-bus unbiased case gives 62.09823 by the exact unquantised recurrence and 6.07708 in the finite FP16 experiment. Large paths can carry much of the expectation. Clipping the integer signal changes those paths again.

### Complex RLC cavity readout

**N1.** The shunted resonator gives $f=(59-32i)/85$, $k=-(5/4+i/2)f$, $s^*=20/29$. Survival means energy never exceeds four times its initial value through step 24. The middle row is exactly at the unbiased boundary.

| Loss | Unbiased radius | Survival by exact recursion, rounded | Survived out of 10,240 |
|---:|---:|---:|---:|
| 1/4 | 583/1020 | 1 | 10,240 |
| 1095/2632 | 1 | .83910563 | 8,597 |
| 1/2 | 53/40 | .14087194 | 1,475 |

Both other gains survive every path at these rates. Survival over 24 steps and decay in the infinite-time limit are different questions.

### Clohessy–Wiltshire covariance after a blackout

**N1.** At $p=1/2$ the table pairs the result weighted by the exact blackout-age law with the Monte Carlo estimate. The error is the symmetric relative trace distortion defined in [the analysis](ANALYSIS.md). Zero means exact recovery. Inflation repairs a failed matrix by adding a common diagonal shift. The alternative stores scaled principal axes.

| State and format | Raw loss of positivity | Error after inflation policy | Error with factors |
|---|---:|---:|---:|
| Position FP16 | .275 / .27360 | 2705.63 / 2688.72 | .53517 / .53183 |
| Full FP16 | .50785 / .50801 | 6529.60 / 6530.67 | .81190 / .79086 |
| Position FP32 | .025 / .02484 | .07831 / .07782 | 7.08e−9 / 7.04e−9 |
| Full FP32 | .09812 / .09816 | 1.59913 / 1.60909 | 1.14e−8 / 1.11e−8 |

The position marginal actually loses positivity less often with blackouts in this family. The added velocity uncertainty fills the thin position direction. The full six-dimensional covariance retains a thin direction. Both storage policies returned positive matrices in every tested cell, with very different costs.

## Replay

The operators use $\mathbb Q$ and $\mathbb Q[i]$ via fractions and pairs of fractions. Quadratic radicals enter only in gain comparisons. The physical panels distinguish these checks from finite sampling and floating-point telemetry.

Run `bash check.sh` here on Linux with Python 3.12 or 3.14, the standard library and core utilities. The script checks the manifest and compares all three outputs byte for byte under isolation, optimisation and warnings as errors. Each program also runs on its own and writes JSON to standard output.

* [exact.py](exact.py) checks rational and Gaussian rational witnesses, Kronecker powers, path sums and cavity survival. Its summary is [exact.json](exact.json).
* [swing.py](swing.py) reduces [incidence.json](incidence.json) and computes [swing.json](swing.json). The five loss rates are $0,1/8,1/4,3/8,1/2$. Each mean and standard error uses the format and gain order in the grid table.
* [orbit.py](orbit.py) propagates the full state and checks storage in [orbit.json](orbit.json). Each pair contains the age-weighted and sampled triples in the orbital table's column order.

[Analysis, physical assumptions, seed ranges and limits](ANALYSIS.md)
