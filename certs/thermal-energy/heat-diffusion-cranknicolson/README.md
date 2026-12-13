# Heat diffusion certificates

A five-cell Crank–Nicolson step can lower squared energy from $1$ to $41/121$ while sending the center temperature from $1$ to $-1/11$. This repository checks that distinction between energy stability and positivity using exact arithmetic.

The Python solver produces rational heat steps. A separate C11 program verifies each equation over integers after clearing denominators. The C11 library also runs conservative fixed-point stencils with scalar, AVX2 and AVX-512F implementations.

## Run the checks

Use Linux, Python 3.10 or newer with its standard library, a C11 compiler, Make and `sha256sum`. The full check needs address and undefined-behavior sanitizer support. SIMD requires x86 compiler intrinsics and runtime CPU support. Other targets use the scalar implementation.

```sh
make check       # checksums, native tests, all three Python modes, sanitizers
make witnesses   # exact modal factors and counterexamples
make bench       # single-thread throughput and speedup
```

For a shorter run, `make test` runs the unit tests and `make verify` checks the distributed records. Regenerate and compare the records without changing the originals.

```sh
make all
python3 -I -B src/records.py --emit > build/steps.txt
cmp data/steps.txt build/steps.txt
./build/verify build/steps.txt
```

## Scope and guarantees

All cells have equal mass. States use row-major order. A periodic face wraps to the opposite side. A missing Neumann neighbor copies the boundary cell, which gives zero outward flux. A two-cell periodic axis has two faces joining the pair. Write $L$ for the positive graph Laplacian, with $(Lu)_i=\sum_{j\sim i}(u_i-u_j)$.

| Step | Grid | Ratio | Guaranteed for each step |
|---|---|---|---|
| FTCS | Periodic or Neumann line | $0\le r\le 1/2$ | Range, mass, nonincreasing energy |
| FTCS | Periodic or Neumann rectangle | $r_x,r_y\ge0$, $r_x+r_y\le1/2$ | Range, mass, nonincreasing energy |
| Backward Euler (BE) | Neumann line | $r>0$ | Range, mass, nonincreasing energy |
| Crank–Nicolson (CN) | Neumann line | $r>0$ | Mass, nonincreasing energy. Range also holds for $r\le1$ |

Range means every new value lies between the previous minimum and maximum. By induction every iterate stays in the initial range, including nonnegativity for nonnegative input. Energy is $E(u)=\sum_i u_i^2$. The results concern the discrete equations. They give no spatial or temporal error estimate for a continuous solution.

**FTCS.** With $r=\kappa\,\Delta t/\Delta x^2$, the line stencil has weights $(r,1-2r,r)$. The rectangle uses horizontal weights $r_x$, vertical weights $r_y$ and center weight $1-2(r_x+r_y)$. Under the stated bounds these are convex averages. Symmetry makes column sums one as well. Summing preserves mass, and applying convexity of the square to each row and summing proves energy contraction.

**Implicit steps.** The solver uses rational Thomas elimination and checks the residual in every row. BE solves $(I+rL)v=u$. At a minimum of $v$, $(Lv)_i\le0$, so $v_i\ge u_i\ge\min u$. At a maximum the inequalities reverse. The matrix has nonpositive off-diagonals and strict row dominance margin one. The minimum argument gives a nonnegative inverse, the M-matrix property. For example, at $r=100$ the two-cell input $(1,0)$ gives $(101,100)/201$.

CN solves $(I+rL/2)v=(I-rL/2)u$. For $r\le1$ the right matrix also has nonnegative entries and row sums one. For all $r>0$, summing either implicit equation gives zero mass residual. With $D(w)=w^TLw=\sum_{\text{faces}}(w_i-w_j)^2$, taking inner products gives the two exact energy losses

$$
E(u)-E(v)=
\begin{cases}
2rD(v)+E(v-u) & \text{BE},\\
(r/2)D(u+v) & \text{CN}.
\end{cases}
$$

**Modes.** For $s=\sin^2(\theta/2)$ and $z=4rs$, the periodic factors are $1-z$, $1/(1+z)$ and $(2-z)/(2+z)$ for FTCS, BE and CN. The CN identity $1-G^2=8z/(2+z)^2\ge0$ holds for every $r>0$. The tests also substitute exact real vectors on four periodic cells directly into the modal equations.

| Step | $r$ | $G(0)$ | $G(\pi/2)$ | $G(\pi)$ |
|---|---|---|---|---|
| FTCS | 1/2 | 1 | 0 | −1 |
| FTCS | 3/5 | 1 | −1/5 | −7/5 |
| BE | 100 | 1 | 1/201 | 1/401 |
| CN | 2 | 1 | −1/3 | −3/5 |
| CN | 100 | 1 | −99/101 | −199/201 |

## Four failure witnesses

| Experiment | Exact observation |
|---|---|
| Periodic FTCS, $r=3/5$, input $(1,0,1,0)$ | Step one has range $[-1/5,6/5]$. The alternating component grows in magnitude by $(7/5)^{12}=13841287201/244140625$ in 12 steps. |
| Neumann CN, $r=2$, centered unit impulse | The output $(2,4,-1,4,2)/11$ has mass one and energy $41/121$. Its center violates positivity and the minimum principle. |
| Replace the left Neumann ghost by zero | From $(4,0,0)$ at $r=1/4$, the update changes from $(3,1,0)$ to $(2,1,0)$. One unit of mass escapes. |
| Periodic unit impulse, 61 cells, $r=1/4$, 4,096 steps | Binary32 mass changes by $+19/33554432$. With $2^{48}$ ticks per unit the integer mass changes by zero. |

The binary32 experiment rounds the left-plus-center sum first, then adds the right contribution and rounds again. The powers-of-two products are exact for this input. Summing the stored values as fractions isolates changes in the temperatures from rounding in a floating-point reduction.

## Fixed-point kernel

[`heat_run`](csrc/heat.h) takes two disjoint arrays of `width * height` signed 64-bit ticks and writes the result back to the first. Use height one for a line. The shift is 2 or 3, giving $r=1/4$ or $1/8$ per active axis. `HEAT_AUTO` selects the widest supported implementation. An unavailable explicit choice returns `HEAT_UNAVAILABLE`.

Each face transfers $\operatorname{trunc}((u_j-u_i)/2^{\mathrm{shift}})$ ticks toward cell $i$ using the old grid. Reversing the edge negates the transfer exactly. Its magnitude is at most $r|u_j-u_i|$, so each cell remains a convex combination of itself and its neighbors. Inputs satisfy $|u_i|\le2^{62}-1$, keeping differences and sums of up to four transfers in signed range.

The kernel agrees with rational FTCS when each face difference is divisible by the denominator. Otherwise rounding changes the dynamics. Small differences can persist indefinitely. The integer oracle in [`src/fixed.py`](src/fixed.py) visits faces once and credits both endpoints. The native implementation gathers fluxes by row.

## Verification results

| Check | Result |
|---|---|
| Distinct rational records | 106 line FTCS, 193 rectangle FTCS, 56 BE, 56 CN. Both verifiers accepted all 411. |
| Python unit tests | 38 passed per mode |
| Source mutations | 125/125 detected across input checks, stencils, implicit solves, energy identities, modes and integer transfers |
| Corrupt records | Both verifiers rejected 858/858, including 376 permutations preserving mass, energy and range |
| Native comparisons | 2,112 trajectories, 46,768 one-step transitions, up to 4,096 steps per trajectory |
| Integer oracle | 497 cases per supported path including automatic dispatch, zero differing bits |
| Sanitizers | Native self-test, valid records and corruption suite passed |

`make r4` runs every Python file under `-I -B`, `-I -O -B` and `-I -B -W error`. `make mutations` applies one edit at a time to an in-memory copy of the Python source. `make corrupt` tests each changed record separately. The build sets `OMP_NUM_THREADS=1` and `WEIGHTS=0`. `SHA256SUMS` covers every tracked file except itself.

### Record format

[`data/steps.txt`](data/steps.txt) contains independent steps, one per LF-terminated ASCII line. Fields use a single space. The first six fields give the method, boundary, width, height, horizontal ratio and vertical ratio. They precede two row-major states of $W H$ rational values each. Here is one complete record.

```text
cn neumann 5 1 2 0 0 0 1 0 0 2/11 4/11 -1/11 4/11 2/11
```

The file has no header. Methods are `ftcs`, `be` and `cn`. Boundaries are `periodic` and `neumann`. Use `ry=0` for a line. Numbers are canonical integers or reduced fractions with a positive denominator greater than one.

Both file verifiers enforce the same finite arithmetic domain. Grids contain 1–256 cells. Absolute numerators and the common denominator of both states must fit signed 64 bits. After clearing denominators, each state value has magnitude at most $10^9$ and each state's squared norm fits signed 64 bits. The two rates use their own common denominator, with that denominator and both scaled rates at most $10^9$. The solver in [`src/heat.py`](src/heat.py) uses arbitrary-precision fractions independently of those file limits.

## Throughput

One x86-64 run, millions of cell updates per second. Each entry is the median of five process CPU timings for 1,024 steps on 16,384 cells. Timings include dispatch and input validation. Each trial starts from the same grid and must match the scalar output byte for byte. Speedups use the scalar time for that row and depend on the machine and compiler.

| Grid and boundary | $r$ | Scalar | AVX2 | AVX-512F |
|---|---|---|---|---|
| 16384 × 1 periodic | 1/4 | 903.17 | 3734.08 (4.13×) | 7355.20 (8.14×) |
| 16384 × 1 periodic | 1/8 | 895.98 | 3724.13 (4.16×) | 6993.42 (7.81×) |
| 256 × 64 Neumann | 1/4 | 445.72 | 1353.66 (3.04×) | 2522.13 (5.66×) |
| 256 × 64 Neumann | 1/8 | 450.29 | 1341.96 (2.98×) | 2564.15 (5.69×) |

Licensed under [Apache-2.0](LICENSE).
