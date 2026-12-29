# Kirchhoff and Tellegen circuit certificates

Increasing a resistance cannot decrease the effective resistance of a passive linear network. On a four-vertex diamond, an ideal short lowers the resistance from $3/2$ to $4/3$. On the same topology, a free directed shortcut raises equilibrium travel time from $3/2$ to $2$ under either of two congestion laws. The [derivations](PROOFS.md) explain why the two conclusions are compatible.

## Reproduce

```sh
make check
```

Use Linux, Python 3.10 or later with the standard library, Make, `sha256sum` and a C11 compiler with target attributes, address and undefined-behaviour sanitisers. The floating-point examples assume binary64 Python floats and round-to-nearest, ties-to-even. No downloads are needed.

`make check` sets `OMP_NUM_THREADS=1`, checks [SHA256SUMS](SHA256SUMS), regenerates all four streams in memory and compares every byte. It runs the independent Python checks in isolated, optimised and warnings-as-errors modes, exercises release and sanitised C binaries, then benchmarks the available paths. Unsupported SIMD paths are skipped. Use `make regen` to **rewrite** the corpus and manifest, `make bench` to repeat the timing run and `make clean` to remove local outputs.

## Exact certificates

[generate.py](generate.py) stamps each edge into the nodal matrix and uses Gauss–Jordan elimination. [check_networks.py](check_networks.py) builds the signed incidence matrix, factors the grounded Laplacian as $LDL^\top$, verifies the inverse by multiplication and checks every node, including ground. The producer and verifier share no computation code. Each exact comparison requires zero residual.

| Stream | Coverage | Independent checks |
| --- | --- | --- |
| [networks](data/networks.jsonl) | 20 networks, 68 cycle generators, 402 unordered vertex pairs | KCL, KVL, Ohm, Tellegen, Thomson, unit-flow energy, Foster, weighted tree enumeration and edge inclusion weights |
| [stars](data/stars.jsonl) | 4 Y–Δ reductions, 31 exterior pairs | Kennelly resistances, full Schur complement and every exterior unit-flow energy |
| [examples](data/examples.jsonl) | 2 delay laws, each checked before and after a shortcut, 2 stiff nodal systems | Path complementarity, linear comparison, exact arithmetic and rational replay of each rounded operation |
| [native](data/native.jsonl) | 10 batches, 1,309 lanes, 11,572 edge instances | 30,988 signed integers compared byte for byte on each available path |

The graph families are a Wheatstone bridge, three- and five-rung ladders, the cube $Q_3$, Petersen graph, $K_4$, $K_{3,3}$, a three-port network, a multigraph with parallel edges and a tree. Each has unit and nonuniform rational versions. Separate re-solves for all 176 single-edge resistance increases agree with the Sherman–Morrison prediction. There are 169 strict increases and seven equalities, including the balanced bridge.

Rational fields use reduced fraction strings, including whole values. Dimensions, indices, cycle coefficients and native data use integers. Vertices and edges are zero-based. Each edge stores `[tail, head, resistance]` with incidence $+1$ at the tail. Vectors follow vertex or edge order. `effective` follows lexicographic unordered pairs. Each `rayleigh` entry gives the resistance increment and updated port resistance. The last vertex of each network is grounded. In the star stream, `n` counts exterior vertices and also labels the eliminated centre.

## Floating-point witnesses

A unit current traverses $0\to1\to2$ with resistances $10^{-8}$ and $10^8$ and node 2 grounded. Eliminate node 0 first. In binary32 a parallel conductance of 9 from 1 to ground keeps the second pivot nonzero. Without it that pivot rounds to zero. Binary64 uses the two original edges alone.

| Arithmetic | Last pivot | Source KCL residual | Rounded branch power minus prescribed input power |
| --- | ---: | ---: | ---: |
| binary32 | $8$ | $128481/262144$ | $1048577/67108864$ |
| binary64 | $2^{-26}$ | $128481/262144$ | $-2962570156667845/134217728$ |
| Exact, either circuit | $9+10^{-8}$ or $10^{-8}$ | $0$ | $0$ |

Recomputing both products exactly on the rounded states still gives an error above 10% of prescribed input power in each case. Tellegen's topological identity with the actual divergence $Bi$ holds exactly. The discrepancy comes from using the specified injection when the computed current fails KCL.

## Native verification

[engine.c](native/engine.c) fuses $Bi$, $B^\top u$, $v^\top i$, $\sum_e r_e i_e^2$ and $BGB^\top u-I$ in one edge traversal. On x86, runtime CPU feature checks enable four-lane AVX2 and eight-lane AVX-512F functions. The scalar implementation handles remainders. All eight possible remainders modulo eight occur.

The first lane of each batch scales a certified unit network to integers. The remaining solution lanes have $g_e r_e=60$ with resistance stored in sixtieths. In total 657 lanes solve the equations and 652 use independent inputs with nonzero residuals. The latter test the operators away from equilibrium.

The [reader](native/verify.c) accepts at most 128 batches, 32 vertices, 64 edges and 1,024 lanes per batch. It enforces $|u|,|i|\le10^6$, $1\le g,r\le10^4$ and $|I|\le10^{12}$. Products of signed 32-bit operands widen to 64 bits. The power kernel multiplies the two unsigned halves of $i^2$ separately, so it requires no AVX-512DQ instructions. The largest possible power sum is $6.4\times10^{17}$, within signed 64-bit range.

The tests reject 192 Python mutations, 100 native mutations per supported path and 59 malformed or corrupted reader inputs. Timing uses the median CPU nanoseconds per edge over seven trials with rotating path order and automatic repetition counts. Speedups divide scalar time by vector time for the five fused evaluations. They exclude parsing, comparison, fault injection and nodal solves.

[Apache License 2.0](LICENSE)
