# Reproducing the checks

Run the full suite from the repository root with

```sh
OMP_NUM_THREADS=1 make check
```

It runs offline. Use Python 3.10 or later, GNU Make, GNU file utilities and an x86-64 C11 compiler supporting the flags in the [Makefile](Makefile), AddressSanitizer and UndefinedBehaviourSanitizer. The complete check needs AVX2 and AVX-512F enabled in both hardware and the operating system. The driver checks support before entering either vector routine. The test suite requires all three paths to run. The rounding experiment assumes the usual round-to-nearest, ties-to-even environment.

| Target | Work |
| --- | --- |
| `make proof` | Run the certificate producer, checker, batch oracle and Python tests in three isolated modes. No native build is needed. |
| `make native` | Generate and check the batch, build optimised and sanitised binaries, then run the rejection and mutation suites. |
| `make bench` | Verify the reference table and time the optimised kernels. |
| `make hashes` | Reconstruct `SHA256SUMS`, compare the bytes and verify every digest. |
| `make regenerate` | Replace both published certificates and the checksum manifest after an intentional change. |
| `make clean` | Remove the generated `build` directory. |

The manifest covers all regular files except itself, the version control directory and `build`. Put local products in `build`. The check leaves the published files untouched. The three modes use `python3 -I -B`, `python3 -I -O -B` and `python3 -I -B -W error`.

## Independent calculations

[The producer](generate.py) evaluates the formulae directly. [The verifier](oracle.py) imports no project code. It checks canonical JSON, the prescribed inputs, lengths of the three arcs, conservation of tensile volume, the factored springback equation and the stress-ratio form of the diffuse limit. It uses the exact neighbouring floats to test both binary32 reversals. The two witnesses lie strictly inside their rounding cells.

The polynomial check bounds every supplied degree and evaluates both sides at four distinct integers. A polynomial of degree at most three with those four roots vanishes identically. For the fracture identity the cleared difference is affine in each of three variables separately, so two values of each variable on a full eight-point grid suffice. The [sign arguments](README.md) then apply throughout the stated domains.

[The batch oracle](batch.py) builds its own rational table. It uses the change in surface lengths, the expanded Gardiner cubic and the stress ratio $\alpha=(1+2\beta)/(2+\beta)$, whereas the native paths work with cleared integer denominators and the factored cubic. Each rational export checks for an exact division before packing. There are no generated C headers, shared formula functions or external packages.

## Batch format

After `make native`, run `build/opt/verify build/batch.bin` to check the full file. The eight bytes `BENDTAB1` and a little-endian unsigned 32-bit row count from 1 through 1,048,576 precede 28 contiguous columns of signed little-endian 32-bit words. Each column contains one word per row. The first 11 columns are inputs. The [header](native/kernels.h) gives their ranges and exact order. The final 17 are expected outputs. Extra bytes, truncation and out-of-range inputs are errors.

* The first eight integers are $R,t,a,A,Y,N,M,B$. Their physical values are $R,t,a/8,A/64,Y/64,N/256,M/256,B/16$. The radius is the inner radius for geometry and the initial reference radius for the independent springback test. These two calculations share a numeric input. Converting a real inside radius to a neutral radius requires the offset described in the [derivation](README.md).
* The last three inputs give independent major strain, minor strain and hardening exponent in units of $2^{-32}$. Comparing the integer sum and the exponent gives the exact Hill decision. The comparison in binary32 rounds each operand, adds, then compares. Scaling all three by a common power of two preserves rounding here because all values stay normal.
* With $p=2R+t$, $d=4(R+t)$ and $h=dR+pt$, the first seven outputs are $p,d,ah,8d,(d-p)t,-pt,h$. These encode $K$, bend allowance and the two fibre strains with a common strain denominator.
* The next four are $32-A,A$ and the retained fraction's numerator and denominator. For $u=RY$ and $v=64t$ the latter pair is $\max(v-2u,0)^2(v+u),v^3$. The same pair gives the angle ratio. Swap the two words for the overbend multiplier when the numerator is positive. A zero numerator signals no permanent set.
* The next pair $L,D$ gives a major strain limit $L/(256D)$. For $B\leq0$ use $16N,16+B$. Otherwise use $32N(256+16B+B^2),(16+B)(512-16B+2B^2)$. Pairs retain their denominators even when reducible.
* Four zero-or-one flags record the strict radius obstruction, the strict forming-limit violation $MD>L$, the exact Hill decision and the rounded Hill decision. Equality never sets a flag. The radius flag alone cannot establish that a bend is safe.

The input bounds give $h\leq22784$, $v\leq1024$ and $u\leq1024$. The non-zero cubic product is bounded by $v^3\leq2^{30}$ because the retained fraction decreases from one. Even when both forming branches are evaluated before selection, $L\leq6266880$, $D\leq40960$ and $MD\leq20971520$. The separate Hill sum is between 1,000,000,000 and 1,120,000,000. All signed results and intermediates fit in 32 bits.

## What the tests exercise

The batch covers every allowed radius, thickness and yield-ratio triple. It includes exact equalities and neighbours, both signs of the strain ratio and a separate sweep around the Hill boundary. [The batch receipt](certificates/batch.json) fixes the count, size and SHA-256 digest of the regenerated binary. Across the 131,101 boundary comparisons, binary32 produces 24,840 false safe decisions and 2,163 false splits. The sweep deliberately concentrates on the boundary, so these counts say nothing about frequencies in production.

[The driver](native/driver.c) checks each of the 71,318,944 result bits per path, and tests prefixes and suffixes of length 0 through 33 and suffixes of length 1,024 through 1,039. Each vector routine masks its last incomplete block. Leading padding spreads columns across cache sets while keeping the end of each input at the allocation boundary. Guards surround every output range.

[Python tests](tests/proof.py) inject individual changes into the producer, verifier, batch arithmetic and every scalar leaf of the two certificates. [Native tests](tests/native.py) compile one source change at a time, link it with unchanged objects and require a mismatch from the affected kernel. Compilation errors, crashes and sanitiser findings fail the suite. The reported mutation percentages refer to those enumerated changes.

The benchmark rotates the order of the three kernels over seven trials of 63 full passes each, using one thread and the process CPU clock. Input decoding, output poisoning, guard checks and result comparison fall outside the timed interval. The driver prints every sample, the median and the ratio of the scalar median to each median. All paths use the same buffers and workload. The scalar build disables automatic vectorisation. The vector builds use explicit intrinsics in separate translation units.
