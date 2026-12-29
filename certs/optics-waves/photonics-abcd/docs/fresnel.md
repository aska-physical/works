# Lossless interfaces

Write `a = n₁` and `b = n₂` for the positive refractive indices of two
isotropic, nonmagnetic dielectrics. The normal points into medium 2.
Use the electric field amplitudes in the local s and p bases of each
wave. The reflected p basis reverses its tangential sign. In this
convention the two reflection amplitudes have opposite signs at
normal incidence. Write `ci, si, ct, st` for incident and transmitted
cosines and sines, respectively.

## Propagating waves

The fields following the tag have the following order.

| Tag | Geometry | Remaining fields |
| --- | --- | --- |
| `FRESNEL` | `a b ci si ct st` | `rs ts rp tp Rs Ts Rp Tp` |
| `BREWSTER` | `a b tanB D ci² si² ct² st²` | `rs ts rp tp Rs Ts Rp Tp` |

In the first row both directions lie on the open first-quadrant unit
circle and satisfy `a si = b st`. Continuity of tangential electric and
magnetic fields requires

```text
1 + rs = ts             a ci (1 - rs) = b ct ts
ci (1 - rp) = ct tp     a (1 + rp) = b tp
```

C checks these four equations directly. Python solves for the reflection
amplitudes using the ratio `ct/ci`. For either polarization the powers
relative to incident normal flux are `R = r²` and
`T = (b ct)/(a ci) t²`. Both verifiers check the individual powers and
their sum. The admittance factor matters even when reflection vanishes.

For Brewster incidence, let `D = a² + b²`. The direction quadruple
equals `(a,b,b,a)/sqrt(D)`, hence `tanB = b/a`. This fixes the positive
roots of all four squared coordinates. Their common scale cancels from
both field equations and the flux ratio. In particular `b ci = a ct`
gives `rp = Rp = 0`, `Tp = 1`, and `Rs = ((b²-a²)/D)²`. The certificate
requires `Rs > 0` to exclude an index-matched interface. A 3 to 4
interface gives `Rs = 49/625`. A 1 to 3/2 interface gives
`Rs = 25/169` even though the incident cosine is `2/sqrt(13)`.

## Total internal reflection

The vacuum wavenumber is the unit of inverse length. The signed value
`K = a² si² - b²` is the negative square of the transmitted normal
wavevector. A positive value selects the decaying branch
`+i sqrt(K)` for the spatial dependence `exp(i k z)`.

| Tag | Fields after the tag |
| --- | --- |
| `TIR` | `a b si K d xs ys xp yp` |
| `CRITICAL` | `a b eta lo hi Klo Keta Khi rs ts rp tp Rs Ts Rp Tp d xs ys xp yp` |

For `a > b` and `b/a < si < 1`, set `c² = 1 - si²` with `c > 0`.
The two pairs encode the reflected phase through
`r = x + i y sqrt(d)`, where `d = c² K`. Taking `(u,w) = (a,1)` for
s and `(b²,a)` for p gives

```text
r = (u c - i w sqrt(K))/(u c + i w sqrt(K))
x = (u² c² - w² K)/(u² c² + w² K)
y = -2 u w/(u² c² + w² K)
```

Thus `x² + d y² = 1`. The complex field equations also fix the sign
of the imaginary part, which a norm check alone would miss.

A `CRITICAL` record checks the incident sines `lo = eta - 1/10000000`,
`eta = b/a` and `hi = eta + 1/10000000`. The three values of `K` must
be negative, zero and positive in that order. At equality the
transmitted wave grazes the interface. The middle eight fields certify
`rs = rp = 1`, `ts = 2`, `tp = 2a/b` and zero transmitted normal power.
The final five fields certify both phases at `hi`.
