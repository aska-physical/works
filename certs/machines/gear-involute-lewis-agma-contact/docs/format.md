# Batch format and arithmetic bounds

A file starts with the eight ASCII bytes `GEARv001`, then the field count 35 and row count $n$ as little-endian unsigned 32-bit integers. The row count must lie between 1 and 1,048,576. Each input column contains $n$ little-endian signed 32-bit integers. A final column contains $n$ unsigned 32-bit reference words. The exact file length is $16+144n$ bytes.

The [driver](../native/driver.c) checks framing, length and [operand bounds](../native/bounds.c) before dispatch. An invalid file exits with status 2. A discrepancy with a reference word exits with status 1. A row may quite legitimately have some or all decisions false. For the published tables the independent reference regenerates the entire byte stream and compares its digest with the [certificate](../certificates/batch.json).

## Columns in file order

| Columns | Inclusive bounds | Meaning |
| --- | --- | --- |
| P, Q | 8–64, 8–72 | Teeth on external gears 1 and 2 |
| M, C2 | 1–4, 1–544 | Module and claimed twice-reference centre distance |
| B1, B2 | 1–3072, 1–3456 | Claimed base radii multiplied by 26 |
| A, B | 1–2000 | Numerator and denominator of $C'/C$ |
| OS, OC, OD | 1–400 | Operating sine and cosine numerators and their common denominator |
| V1, V2 | 1–512, −512 to −1 | Signed angular speeds |
| T1, T2 | 1–25000, 1–28000 | Floors of the tip tangent lengths in units of $m/1664$ |
| X | −169 to 169 | Shift multiplied by 169 |
| W, WIDTH | 1–4096, 1–32 | Tangential load in N and width in mm |
| Y, J, K | 1–31, 1–31, 16–48 | Lewis and bending factors multiplied by 32, service product multiplied by 16 |
| ALLOW | 1–1024 | Allowable bending stress in MPa |
| E, H | 1–640, 1–3600 | $Z_E^2/60$ and allowable squared contact stress divided by 169 |
| FORM | 3187600–3187700 | Lewis factor multiplied by $2^{23}$ in the rounding experiment |
| SUN, RING, PLANET | 1–128 | Positive tooth counts |
| NP | 2–6 | Number of equally spaced planets |
| WS, WR, WC | −4096 to 4096 | Sun, ring and carrier angular velocities |
| TS, TR, TC | −4096 to 4096 | Applied torques in the same order |

## Decisions

Within a range, the meanings in the right column follow increasing bit order. Bit zero is least significant. The reference pressure angle has sine 5/13 and cosine 12/13. The unshifted contact calculation, shift experiment, stress tests, rounding experiment and planetary train are separate questions in each row.

| Bits | Conditions for a one |
| --- | --- |
| 0–1 | Reference pitch tangency, both base radii correct |
| 2–3 | Operating sine and cosine on the unit circle, expansion at least one with the correct operating cosine |
| 4–5 | Signed speed relation by teeth, signed speed relation by supplied base radii |
| 6–7 | Correct first and second tip tangent floors |
| 8 | Valid geometry in bits 0–3 and 6–7 with usable rack flanks at both ends of contact |
| 9–10 | Usable with proven overlap, usable with a proven gap |
| 11–12 | First gear clears the unshifted full-depth rack at 20°, then 14.5° |
| 13–15 | Clears at the reference angle without shift, clears with shift, lies exactly at the shifted boundary |
| 16–18 | Lewis, modified bending and squared contact stresses respectively at or below their limits |
| 19–20 | Lewis and squared contact stress at or below their limits at four times the load |
| 21–23 | Exact safety factor exceeds one, rounded factor exceeds one, strict false pass |
| 24–28 | Coaxiality, integral indexing, defined and correct Willis ratio, torque balance, power balance |
| 29 | All of bits 24–28, non-zero sun torque and positive neighbouring tip clearance |
| 30–31 | Exact Lewis equality and exact squared contact equality at the original load |

## Why the integer tests work

**Contact.** In the length unit $m/1664$ the squared tangent is $4096(25z^2+676(z+1))$. Checking $T^2\leq t^2<(T+1)^2$ proves the supplied floor. The working span in these units is $768(P+Q)\,OS/OC$. The reference proves that the base pitch lies strictly between 4825 and 4826 units. The low path bound uses both floors, the high bound adds two units. A low bound of at least 4826 proves overlap and a high bound of at most 4825 proves a gap. If the interval is too wide, both bits stay clear even when bit 8 is set. One such pair has 16 and 49 teeth at operating cosine 77/85. The [individual witnesses](../certificates/geometry.json) use tighter enclosures.

**Undercut.** The two lower sine-squared bounds in millionths are 116977 and 62690. The reference verifies that increasing either by one cannot change any decision in range. At the reference angle the shifted criterion reduces to $25P+2X\ge338$.

**Loads.** Let $L$ be the allowable bending stress and $b$ the width. The native comparisons use $32W\le bmYL$, $2WK\le bmJL$ and $EW(P+Q)\le HbmPQ$ with the encoded fields. Fourfold loading multiplies the left sides of the first and third inequalities by four.

**Binary32.** The rounding experiment varies only FORM in the [false pass](derivations.md#a-strict-false-pass). With $U=87\,\mathrm{FORM}$ the exact section is $U/2^{23}$. Its binary32 spacing is $32/2^{23}$. Let $S$ be $U$ rounded to a multiple of 32, ties to even. Since $6612\cdot2^{23}=200\cdot277327377+696$, the exact test is $200(U-277327377)>696$. Equality is impossible.

The stress lies between 128 and 256. To round strictly below 200 it must fall below the midpoint $200-2^{-17}$, since 200 wins a tie. One step below 200 already gives $200/(200-2^{-16})>1+2^{-24}$, so the rounded safety factor also exceeds one. The combined rounded test reduces to

$$
200(S-277327377)-696 > \lfloor S/2^{17}\rfloor.
$$

**Planetary spacing.** The scalar implementation uses the integer remainder. The vector implementations multiply the tooth sum by $\lceil65536/N_p\rceil$ and shift right by 16. The quotient error before truncation is less than $256/65536$, smaller than $1/6$. This preserves the floor for every permitted tooth sum and divisor. Multiplying back tests divisibility.

For neighbouring tips the native numerator table for $\sin^2(\pi/N_p)$ has entries 220, 165, 110, 76 and 55 with denominator 220. Only the five-planet entry is inexact. The reference checks all 16,384 sun and planet count pairs against $(5-\sqrt{5})/8$, testing the sign before squaring. The rational substitute gives exactly the same strict decisions throughout this finite domain.

## Overflow

All arithmetic operands are checked before any kernel runs. The maximum contact capacity is $3600\cdot32\cdot4\cdot64\cdot72=2123366400$, below $2^{31}-1$. The fourfold demand is at most 1,426,063,360. The largest tangent endpoint square is $28001^2=784056001$. Five times the cleared span is at most 208,896,000. The three absolute power products sum to at most 50,331,648. The rounded section numerator is below 278 million. Subtracting the reference numerator **before** multiplication by 200 keeps the residual in range. The result word uses unsigned bits throughout.
