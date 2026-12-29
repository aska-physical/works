# Fracture energy and fatigue life

A crack that grows from 10 to 20 mm in half-length at a fixed tensile stress of 100 MPa can cross the fracture threshold while the nominal stress remains below a quarter of the 450 MPa yield strength. With a constant geometry factor of 6/5 and a toughness of 30 MPa√m, the squared stress intensity rises from $144\pi$ to $288\pi$ MPa² m. The resistance is 900 MPa² m. The [size-effect certificate](certs/fracture.json) checks the crossing without rounding either square root.

The repository checks the arithmetic behind mode I fracture, fatigue growth and a through-wall stability screen. The examples use synthetic inputs. Applying them to a component requires material data, a geometry solution and an assessment of load history, constraint and detectability. The results alone cannot set an aircraft inspection interval or qualify a pressure vessel.

## Reproduce the results

Run the [check target](BUILD.md) to regenerate and verify the certificates, compare every native output word with rational arithmetic and time the scalar, AVX2 and AVX-512F implementations. The C11 kernels process 16,387 inspection records in both optimised and sanitised builds. Each benchmark reports the median of seven single-threaded CPU times. The [native record format](native/README.md) includes a worked inspection and the bounds on every integer product.

The ten theorem records cover the enclosure of $\pi$, Griffith and Irwin equivalence, the size effect, plastic zone scaling, three Paris integrals, sensitivity to initial flaw size, threshold arrest and the through-wall inequality. Six counterexamples test the qualifications below. The [symbolic checks](tests/identities.py) clear denominators and compare polynomial coefficients in independent variables. The [witness verifier](verify.py) checks specific inputs, inequalities, integration constants and rounding cells independently of the generator.

## Fracture before nominal yield

For a tensile stress $\sigma$, crack half-length $a$ and fixed geometry factor $Y$, linear elasticity gives

$$
K_I^2=Y^2\sigma^2\pi a,\qquad G=K_I^2/E'.
$$

In plane stress $E'=E$. In plane strain $E'=E/(1-\nu^2)$. For $E>0$, $-1<\nu<1/2$ and $\nu\ne0$, plane strain is stiffer. At the same non-zero $K_I$, the release rate falls by $\nu^2K_I^2/E$. At $\nu=0$ the two values coincide. The [Griffith energy balance](https://civil.colorado.edu/~saouma/files/Fracture-Mechanics-Saouma.pdf) for an ideally brittle central crack with $Y=1$ gives

$$
\sigma_f^2\pi a=2E'\gamma_s,\qquad G_c=2\gamma_s.
$$

The applied $G$ changes with constraint at fixed intensity. The assumed work of creating two surfaces stays the same. Measured toughness may include additional dissipation.

Doubling $a$ doubles $K_I^2$, so the margin $K_{Ic}/K_I$ falls by a factor of $\sqrt{2}$. With a fixed toughness and yield strength $\sigma_y$,

$$
a_{\rm crit}=\frac{K_{Ic}^2}{\pi Y^2\sigma_y^2},\qquad
\sigma_y^2-\sigma_f^2=\sigma_y^2\frac{a-a_{\rm crit}}{a}.
$$

Thus $a>a_{\rm crit}$ puts the predicted fracture stress below nominal yield. The distance below yield depends on $a/a_{\rm crit}$. Thickness alone cannot establish the failure mode.

### Small-scale yielding

The estimates $r_p=K_I^2/(2\pi\sigma_y^2)$ in plane stress and $r_p=K_I^2/(6\pi\sigma_y^2)$ in plane strain give a threefold difference in radius. This ratio does not measure stress triaxiality.

The examples choose $r_p/a\le1/10$ as a screening rule. At $Y=1$ and $\sigma=\sigma_y/2$ the two ratios are $1/8$ and $1/24$. The plane-stress screen fails, yet a section retaining nine tenths of its area carries a mean net stress of only $5\sigma_y/9$. Failure of this screen calls for further assessment. It cannot establish plastic collapse. [ASTM E399](https://store.astm.org/standards/e399) considers crack size, thickness, ligament and additional test conditions when qualifying plane-strain toughness.

## Constant-amplitude fatigue

The [Paris–Erdogan law](https://eng.libretexts.org/Courses/California_State_Polytechnic_University_Humboldt/Mechanics_and_Science_of_Materials/Chapter_6%3A_Mechanical_Behavior_of_Materials_Part_II) assumes $da/dN=C(\Delta K)^m$ over the growth interval. Write $D=Y\Delta\sigma_{\rm eff}$ and hold $D$ and $C$ positive and constant. Substituting $u=\sqrt a$ reduces the scaled integral to $\int 2u^{1-m}\,du$. The verifier differentiates each proposed primitive before checking its endpoints.

| Exponent | Exact value of $N C D^m \pi^{m/2}$ between $a_0$ and $a_c$ |
| --- | --- |
| 2 | $\log(a_c/a_0)$ |
| 3 | $2(1/\sqrt{a_0}-1/\sqrt{a_c})$ |
| 4 | $(a_c-a_0)/(a_0a_c)$ |

The [oracle](oracle.py) keeps the logarithm and radicals symbolic, with rational bounds on the resulting cycles. Replacing $a_c$ by infinity at $m=4$ adds a fraction $a_0/a_c$ of the infinite-endpoint life. Halving $a_0$ at a fixed finite endpoint multiplies life by

$$
\frac{N(a_0/2,a_c)}{N(a_0,a_c)}
=2+\frac{a_0}{a_c-a_0}.
$$

The factor is $199/99$ when $a_c=100a_0$, and exactly three when $a_c=2a_0$. Doubling is the limiting result as $a_0/a_c$ tends to zero.

### Closure and arrest

For $\sigma_{\max}>0$ the illustrative opening rule takes $\Delta\sigma_{\rm eff}=\sigma_{\max}-\max(0,\sigma_{\min})$. At $R=-1/2$, counting the compressive part gives a rate $81/16$ times as large at $m=4$ when both ranges propagate. Actual closure depends on loading history and the material, particularly near threshold. [ASTM E647](https://store.astm.org/standards/e647) describes these limitations.

The inspection first compares the peak intensity with toughness. For a subcritical peak it sets growth to zero at and below $\Delta K_{\rm th}$. With unchanged loads and no other damage mechanism the crack then remains stationary indefinitely. The hard threshold is an assumption. Short cracks, changing loads and environmental attack can invalidate that inference.

### A lost cycle in binary32

The [rounding witness](binary32.py) takes adjacent binary32 lengths $2-2^{-22}$ and $2-2^{-23}$. Both reciprocals round to the same word, so subtracting them gives zero. With the constant life multiplier normalised to $2^{25}$, the exact remaining life is $140737488355328/140737463189505$ cycles. Subtracting the lengths first and dividing by their product gives the correctly rounded result in this case. Integer midpoint inequalities check each rounding decision, including ties to even.

## Through-wall stability and leak detection

Assume the through-wall half-length equals wall thickness $t$. Under the same tensile loading and geometry, the structural screen passes precisely when

$$
K_I(t)<K_{Ic}\quad\Longleftrightarrow\quad
\pi (Y\sigma)^2t<K_{Ic}^2.
$$

Equality fails. A stable through-wall flaw can still leak at half the detection limit. A [leak-before-break assessment](https://www.nrc.gov/sr0933/section-3-new-generic-issues/issue-119-piping-review-committee-recommendations-piping-rupture-requirements-and-decoupling-seismic) also needs a credible flaw shape, leak rate, detector sensitivity and enough time to detect and respond before instability.

[Apache-2.0 licence](LICENSE)
